import ShannonC7.Defs
import Mathlib

/-!
# Submultiplicative Functionals as Shannon-Capacity Upper Bounds

This module formalizes the elementary general reduction

> If `F` is a nonnegative graph functional with `α(G) ≤ F(G)` for all finite graphs `G`
> and `F(G ⊠ H) ≤ F(G) F(H)` for all finite graphs `G, H`, then `Θ(G) ≤ F(G)`.

The file is standalone: it imports only `ShannonC7.Defs` (for the strong product, the
iterated strong powers `strongPow`, the independence number and `shannonCapacity`) and
Mathlib. It does not import `ShannonC7.ComplementDuality`.

## Main results

- `shannonCapacity_le_of_submult` — single-graph numerical reduction: if `0 ≤ F`,
  `α(G) ≤ F` and `α(G^⊠d) ≤ F^d` for all `d > 0`, then `Θ(G) ≤ F`.
- `ScratchSubmult` — a local, universe-polymorphic copy of the (three-field) graph
  functional interface (`val`, `ge_indepNum`, `submult`). It is *not* claimed to be
  definitionally equal to `ShannonC7.SubmultGraphFunctional`; the latter lives in
  `ShannonC7.ComplementDuality` and is not imported here.
- `pow_indepNum_le_of_submult` — the power bound `α(G^⊠d) ≤ F(G)^d` for every `d > 0`,
  derived from `ScratchSubmult` with an induction that avoids any normalization
  assumption on `F` at the one-vertex graph.
- `shannonCapacity_le_of_scratchSubmult` — the resulting capacity upper bound
  `Θ(G) ≤ F(G)`.
- `shannonCapacity_le_of_functional` — the same reduction stated for a bare function
  `F` with pointwise dominance and submultiplicativity hypotheses.

## Proof trick: removing the trailing unit factor

In `ShannonC7.Defs`, the recursion is `strongPow G 0 = ⊥` and
`strongPow G (d + 1) = G ⊠ strongPow G d`, so `strongPow G 1` is `G ⊠ ⊥` on
`V × PUnit`, not literally `G`. A functional `F` satisfying only `α ≤ F` and
submultiplicativity need not satisfy `F(G ⊠ ⊥) ≤ F(G)` (multiplicativity only yields
`F(G ⊠ ⊥) ≤ F(G) F(⊥)`). To keep the reduction valid for the exact three-field
interface, we define a unit-free nested power `strongPowPos` with
`strongPowPos G 0 = G` and `strongPowPos G (d + 1) = G ⊠ strongPowPos G d`
(so `strongPowPos G d` has `d + 1` copies of `G`). It is isomorphic to
`strongPow G (d + 1)` for every `d`, and the induction on `F` runs on `strongPowPos`
directly, where the base case is `F(G) ≤ F(G)^1`. Independence numbers are
isomorphism-invariant (`ShannonC7.iso_indepNum_eq`), which transfers the bound back to
`strongPow G d`.
-/

namespace ShannonC7

universe u

/-! ## Single-graph numerical reduction -/

/-- **Single-graph reduction.** If a real number `F` is nonnegative, dominates `α(G)`
and dominates the independence numbers of every positive strong power of `G` by
`F ^ d`, then `Θ(G) ≤ F`. This is a direct repackaging of `shannonCapacity_le`. -/
theorem shannonCapacity_le_of_submult {V : Type u} [Fintype V] (G : SimpleGraph V)
    (F : ℝ) (hF : 0 ≤ F) (hα : (G.indepNum : ℝ) ≤ F)
    (hpow : ∀ d : ℕ, 0 < d → ((strongPow G d).indepNum : ℝ) ≤ F ^ d) :
    shannonCapacity G ≤ F := by
  -- `hα` is the `d = 1` shadow of `hpow`; it is kept in the interface for readability.
  have _ := hα
  exact shannonCapacity_le G hF hpow

/-! ## A local submultiplicative graph-functional interface -/

set_option linter.unusedFintypeInType false in
/-- Local, universe-polymorphic version of the submultiplicative graph-functional
interface: `val` is a real-valued functional on finite graphs, `ge_indepNum` says it
dominates the independence number, and `submult` says it is submultiplicative under the
strong product `⊠`.

This is a scratch declaration for the staged Round-1 formalization. It is field-for-field
the same interface as `ShannonC7.SubmultGraphFunctional` (from
`ShannonC7.ComplementDuality`, which is not imported here), generalized to an arbitrary
universe `u`; no definitional equality with that repository structure is claimed. -/
structure ScratchSubmult where
  val : ∀ {V : Type u} [Fintype V], SimpleGraph V → ℝ
  ge_indepNum : ∀ {V : Type u} [Fintype V] (G : SimpleGraph V), (G.indepNum : ℝ) ≤ val G
  submult : ∀ {V W : Type u} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W),
    val (G ⊠ H) ≤ val G * val H

/-! ## The unit-free nested strong power -/

/-- Vertex type of the unit-free `(d + 1)`-fold strong power: `d + 1` copies of `V`.
`StrongPowPosV V 0 = V`, `StrongPowPosV V 1 = V × V`, and so on. -/
def StrongPowPosV (V : Type u) : ℕ → Type u
  | 0 => V
  | d + 1 => V × StrongPowPosV V d

instance instFintypeStrongPowPosV {V : Type u} [Fintype V] :
    ∀ d, Fintype (StrongPowPosV V d)
  | 0 => (inferInstance : Fintype V)
  | d + 1 =>
      letI : Fintype (StrongPowPosV V d) := instFintypeStrongPowPosV d
      instFintypeProd V (StrongPowPosV V d)

/-- The unit-free nested strong power: `strongPowPos G 0 = G` and
`strongPowPos G (d + 1) = G ⊠ strongPowPos G d`. -/
def strongPowPos {V : Type u} (G : SimpleGraph V) :
    (d : ℕ) → SimpleGraph (StrongPowPosV V d)
  | 0 => G
  | d + 1 => G ⊠ strongPowPos G d

/-- The unit-free nested power is isomorphic to the `ShannonC7.Defs` nested power
`strongPow`, which appends a trailing `⊥` on `PUnit`. -/
def strongPowIsoStrongPowPos {V : Type u} (G : SimpleGraph V) :
    (d : ℕ) → strongPow G (d + 1) ≃g strongPowPos G d
  | 0 => {
      toEquiv := Equiv.prodPUnit V
      map_rel_iff' := by
        intro x y
        rcases x with ⟨a, u⟩
        rcases y with ⟨b, v⟩
        cases u
        cases v
        change G.Adj a b ↔ (strongPow G 1).Adj (a, PUnit.unit) (b, PUnit.unit)
        rw [show strongPow G 1 = G ⊠ strongPow G 0 from rfl, strongProd_adj]
        constructor
        · intro h
          refine ⟨?_, Or.inr h, Or.inl rfl⟩
          intro hEq
          exact h.ne (congrArg Prod.fst hEq)
        · rintro ⟨hne, h | h, _⟩
          · exact absurd (Prod.ext h rfl) hne
          · exact h }
  | d + 1 =>
      strongProdCongr (.refl) (strongPowIsoStrongPowPos G d)

/-! ## The power induction and the capacity bound -/

/-- **Power bound.** For a `ScratchSubmult` functional `F` and a finite graph `G` with
`0 ≤ F(G)`, the independence number of every positive strong power of `G` is bounded by
`F(G)^d`. The induction runs on the unit-free nested power `strongPowPos`, so no
normalization hypothesis on `F` at the one-vertex graph is required. -/
theorem pow_indepNum_le_of_submult (F : ScratchSubmult.{u}) {V : Type u} [Fintype V]
    (G : SimpleGraph V) (hFG : 0 ≤ F.val G) :
    ∀ d : ℕ, 0 < d → ((strongPow G d).indepNum : ℝ) ≤ (F.val G) ^ d := by
  have hFpow : ∀ e : ℕ, F.val (strongPowPos G e) ≤ (F.val G) ^ (e + 1) := by
    intro e
    induction e with
    | zero =>
        change F.val G ≤ (F.val G) ^ 1
        rw [pow_one]
    | succ e ih =>
        change F.val (strongPowPos G (e + 1)) ≤ (F.val G) ^ (e + 2)
        have hstep := F.submult G (strongPowPos G e)
        have hmul := mul_le_mul_of_nonneg_left ih hFG
        calc F.val (strongPowPos G (e + 1))
            = F.val (G ⊠ strongPowPos G e) := rfl
          _ ≤ F.val G * F.val (strongPowPos G e) := hstep
          _ ≤ F.val G * (F.val G) ^ (e + 1) := hmul
          _ = (F.val G) ^ (e + 2) := by
                rw [show e + 2 = (e + 1) + 1 by omega, pow_succ]
                ring
  intro d hd
  cases d with
  | zero => exact absurd hd (lt_irrefl 0)
  | succ e =>
      rw [iso_indepNum_eq (strongPowIsoStrongPowPos G e)]
      exact (F.ge_indepNum (strongPowPos G e)).trans (hFpow e)

/-- **Submultiplicative functional upper bound.** Every `ScratchSubmult` functional
upper-bounds the Shannon capacity of every finite graph: `Θ(G) ≤ F(G)`. -/
theorem shannonCapacity_le_of_scratchSubmult (F : ScratchSubmult.{u}) {V : Type u}
    [Fintype V] (G : SimpleGraph V) : shannonCapacity G ≤ F.val G := by
  have hFG : 0 ≤ F.val G := (Nat.cast_nonneg G.indepNum).trans (F.ge_indepNum G)
  exact shannonCapacity_le_of_submult G (F.val G) hFG (F.ge_indepNum G)
    (pow_indepNum_le_of_submult F G hFG)

/-- The same reduction for a bare functional `F` given by pointwise dominance and
submultiplicativity hypotheses rather than a bundled structure. -/
theorem shannonCapacity_le_of_functional {V : Type u} [Fintype V] (G : SimpleGraph V)
    (F : ∀ {W : Type u} [Fintype W], SimpleGraph W → ℝ)
    (hα : ∀ {W : Type u} [Fintype W] (H : SimpleGraph W), (H.indepNum : ℝ) ≤ F H)
    (hsub : ∀ {W₁ W₂ : Type u} [Fintype W₁] [Fintype W₂]
      (H₁ : SimpleGraph W₁) (H₂ : SimpleGraph W₂), F (H₁ ⊠ H₂) ≤ F H₁ * F H₂) :
    shannonCapacity G ≤ F G :=
  shannonCapacity_le_of_scratchSubmult
    { val := F, ge_indepNum := hα, submult := hsub } G

/-! ## Axiom audit -/

#print axioms ShannonC7.shannonCapacity_le_of_submult
#print axioms ShannonC7.pow_indepNum_le_of_submult
#print axioms ShannonC7.shannonCapacity_le_of_scratchSubmult
#print axioms ShannonC7.shannonCapacity_le_of_functional

end ShannonC7
