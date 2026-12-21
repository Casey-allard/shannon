/-
Copyright (c) 2026 Stefan Szeider. All rights reserved.
Released under the Apache License, Version 2.0 (see LICENSE_OAI or LICENSE_ANTHROPIC, the same text).
SPDX-License-Identifier: Apache-2.0
Author: Stefan Szeider
This file was developed with Claude Code.
-/
import OAI.Hierarchy.FlatPrices
import OAI.LinearAlgebra.SpectralBooks.PriceOrdinary
import Nc.Flag.Cases

/-!
# OpenAI's spectral flats give Anthropic's flat hypothesis

`OAI.Hierarchy.HasSpectralFlat K d` (openai/math) says that there are spectral placement prices over the
field `K` on the Euclidean space of dimension `d`. `Nc.Flag.CaseOne K` (anthropics/formal-math, the flat
hypothesis `Paper.Flat K`) says that every finite family of points of a Euclidean space, with its distances,
is a price over `K`. The theorem `Bridge.caseOne_of_flats` derives the second from the first in every
dimension.

The proof, for a finite set `S` of at least two points of a metric space with spectral placement prices `P`:
OpenAI's normalization gives one normalized spectral point `φ` on the tensor classes over `S` and the scale
`δ > 0` (the price of the binary diagonal on `S`) with `price T x = δ * log₂ φ(T)` for every nonzero tensor
placed in `S`.
* `toRaw` reads an Anthropic tensor over the parties `S` as an OpenAI tensor with the same legs and array; it
  commutes with `1` and products, and turns a sum of restrictions into an ordinary sum of restrictions.
* `specOf φ`, the function `t ↦ φ(toRaw t)`, is an Anthropic spectral point: nonnegativity, `F 1 = 1` and
  multiplicativity are clauses of the definition of `normalizedSpectrum`, and subadditivity on covers follows
  from OpenAI's `ordinary_sum_value_le` (additivity of `φ` on direct sums and monotonicity under restriction).
* Anthropic's wire `push ![a, b] (unit K (Fin 2) 2)` and OpenAI's grouped diagonal
  `(Raw.diagonal (Fin 2) K (Fin 2)).group ![a, b]` have the same legs and the same entries, and the field
  `wire` of `SpectralPlacementPrices` gives the price `dist a b`. Hence `dist a b = δ * (specOf φ).e a b`: the distance function on `S` is in
  Anthropic's cone of spectral metrics with the constant `c = δ`, exactly, with no limit needed.
* A set with at most one point has distance function `0`, a price by Anthropic's `isPrice_zero`; a family with
  repeated points is handled by Anthropic's `isPrice_of_finset`, which reduces prices to finite subsets.
-/

namespace Bridge

open OAI.LinearAlgebra.SpectralBooks OAI.LinearAlgebra.SpectralBooks.SiteTensor
open Ov Nc.Price

section Tensors

variable {K : Type} [Field K]

/-- An Anthropic tensor as an OpenAI coefficient tensor: the same legs and the same array. -/
def toRaw {I : Type} (t : Ten K I) : Raw.{0} I K := ⟨t.ι, t.fin, t.val⟩

/-- A sum over a finite product type does not depend on the `DecidableEq` instance of the index type. (The
Anthropic files use the instance of the parties, the OpenAI files the classical one.) -/
theorem sum_pi_decEq {I : Type} [Fintype I] {A : I → Type} [∀ i, Fintype (A i)] {M : Type}
    [AddCommMonoid M] (d₁ d₂ : DecidableEq I) (f : (∀ i, A i) → M) :
    (@Finset.univ _ (@Pi.instFintype I A d₁ _ _)).sum f =
      (@Finset.univ _ (@Pi.instFintype I A d₂ _ _)).sum f := by
  rw [Subsingleton.elim d₁ d₂]

variable {I : Type} [Fintype I] [DecidableEq I]

omit [DecidableEq I] in
theorem toRaw_one : ofRaw (toRaw (1 : Ten K I)) = 1 :=
  (ofRaw_eq_iff.mpr (Raw.reindex_equivalent (fun _ => Equiv.refl _) fun _ => rfl)).trans ofRaw_one

omit [DecidableEq I] in
theorem toRaw_mul (s t : Ten K I) : ofRaw (toRaw (s * t)) = ofRaw (toRaw s) * ofRaw (toRaw t) := by
  rw [← ofRaw_mul]
  exact ofRaw_eq_iff.mpr (Raw.reindex_equivalent (fun _ => Equiv.refl _) fun _ => rfl)

/-- The array obtained by Anthropic's local maps is an OpenAI restriction. -/
theorem app_restricts {s t : Ten K I} (L : Ten.Loc s t) :
    ofCoeffs (fun x => Ten.app L x) ≤ ofRaw (toRaw t) :=
  ofRaw_le_iff.mpr ⟨L, fun _ =>
    (Finset.sum_congr rfl fun _ _ => mul_comm _ _).trans (sum_pi_decEq _ _ _)⟩

/-- The Anthropic spectral point given by an OpenAI normalized spectral point. -/
noncomputable def specOf [Nonempty I]
    (φ : normalizedSpectrum (fun a b : TensorClass.{0} I K => a ≤ b)) : Spec K I where
  F t := (φ.val (ofRaw (toRaw t)) : ℝ)
  nonneg _ := NNReal.coe_nonneg _
  one := by
    show (φ.val (ofRaw (toRaw (1 : Ten K I))) : ℝ) = 1
    rw [toRaw_one, φ.2.2.1, NNReal.coe_one]
  mul s t := by
    show (φ.val (ofRaw (toRaw (s * t))) : ℝ) = φ.val (ofRaw (toRaw s)) * φ.val (ofRaw (toRaw t))
    rw [toRaw_mul, φ.2.2.2.2.1, NNReal.coe_mul]
  le_sum := by
    intro κ _ s b hsb
    obtain ⟨L, hL⟩ := hsb
    show (φ.val (ofRaw (toRaw s)) : ℝ) ≤ ∑ k, (φ.val (ofRaw (toRaw (b k))) : ℝ)
    let T : κ → (∀ p, s.ι p) → K := fun k x => Ten.app (L k) x
    have hs : ofRaw (toRaw s) = ofCoeffs (∑ k, T k) := by
      have hval : s.val = ∑ k, T k := funext fun x => by rw [hL x, Finset.sum_apply]
      show ofRaw ⟨s.ι, s.fin, s.val⟩ = ofRaw ⟨s.ι, _, ∑ k, T k⟩
      rw [hval]
    have hsum : φ.val (ofRaw (toRaw s)) ≤ ∑ k, φ.val (ofCoeffs (T k)) := by
      rw [hs]
      exact ordinary_sum_value_le φ T
    have hle : ∑ k, φ.val (ofCoeffs (T k)) ≤ ∑ k, φ.val (ofRaw (toRaw (b k))) :=
      Finset.sum_le_sum fun k _ => φ.2.2.2.2.2 _ _ (app_restricts (L k))
    exact_mod_cast hsum.trans hle

/-- Anthropic's unit tensor with two legs of size 2 and OpenAI's binary diagonal have the same entries. -/
theorem unit_val_eq_diagonal (y : Fin 2 → Fin 2) :
    (Ten.unit K (Fin 2) 2).val y = (Raw.diagonal (Fin 2) K (Fin 2)).coeff y := by
  rw [unit_two_val]
  simp only [Raw.diagonal, Fin.sum_univ_two, funext_iff, Fin.forall_fin_two]
  generalize y 0 = a
  generalize y 1 = b
  fin_cases a <;> fin_cases b <;> simp

/-- Anthropic's wire is OpenAI's binary diagonal grouped at its two ends. -/
theorem toRaw_wire (p q : I) :
    ofRaw (toRaw (Ten.wire K 2 p q)) = ofRaw ((Raw.diagonal (Fin 2) K (Fin 2)).group ![p, q]) :=
  ofRaw_eq_iff.mpr (Raw.reindex_equivalent (fun _ => Equiv.refl _) fun x =>
    unit_val_eq_diagonal (fun j => x (![p, q] j) ⟨j, rfl⟩))

end Tensors

section Prices

variable {K : Type} [Field K]

theorem diagonal_coeff_ne_zero : (Raw.diagonal (Fin 2) K (Fin 2)).coeff ≠ 0 := by
  intro h
  have h0 : (Raw.diagonal (Fin 2) K (Fin 2)).coeff (fun _ => (0 : Fin 2)) = 0 := by rw [h]; rfl
  simp [Raw.diagonal, funext_iff] at h0

/-- In a metric space with spectral placement prices over `K`, the distance is a price in Anthropic's sense. -/
theorem isPrice_dist {X : Type} [MetricSpace X] (P : SpectralPlacementPrices K X) :
    IsPrice K (fun a b : X => dist a b) := by
  classical
  refine isPrice_of_finset fun S => ?_
  rcases subsingleton_or_nontrivial S with hS | hS
  · have h0 : (fun a b : S => dist (a : X) (b : X)) = fun _ _ => 0 := by
      funext a b
      rw [Subsingleton.elim a b, dist_self]
    rw [h0]
    exact isPrice_zero
  · obtain ⟨φ, hδ, hφ⟩ := P.normalized_group (Function.Embedding.subtype (· ∈ S))
    refine isPrice_of_mem (subset_closure ⟨specOf φ, _, hδ.le, ?_⟩)
    funext a b
    have h1 := P.wire (Function.Embedding.subtype (· ∈ S) ∘ ![a, b])
    have h2 := hφ ![a, b] (Raw.diagonal (Fin 2) K (Fin 2)) diagonal_coeff_ne_zero
    rw [← toRaw_wire, h1] at h2
    exact h2

end Prices

/-- **OpenAI's spectral flats give Anthropic's flat hypothesis.** If over the field `K` there is a spectral
flat (OpenAI's `HasSpectralFlat`) in every dimension, then the flat case of Anthropic's dichotomy
(`Nc.Flag.CaseOne`, which is `Paper.Flat`) holds over `K`. -/
theorem caseOne_of_flats (K : Type) [Field K] (h : ∀ d : ℕ, OAI.Hierarchy.HasSpectralFlat K d) :
    Nc.Flag.CaseOne K := by
  intro k V _ E n f
  obtain ⟨P⟩ := h k
  exact isPrice_dist P n (E ∘ f)

end Bridge
