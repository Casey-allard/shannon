import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.Decimal
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.NonPerronBarrier
import ShannonC7.ComplementLower
import ShannonC7.LayeredSubstLower
import ShannonC7.ContinuousTorusAndCatalytic
import ShannonC7.Haemers
import ShannonC7.HigherOrderPartitionRank
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
# Stage 20 Cycle 1 Pure-Kernel Lean 4 Formalization (`formal-verifier-20`)

Formalizes Stage 20 Cycle 1's verified **WORLD RECORDS** and **ZERO-`sorry`** theorems across all
four wedges (ZERO edits to `ShannonC7/`, ZERO `native_decide`, ZERO `sorry`, ZERO warnings):

1. **Section 1 — Wedge C WORLD RECORD #1 (`Θ(C₇ᶜ) ≥ 2.044638199159922`, beating `ComplementLower.lean` by `+0.007939`!):**
   - `thmC1_c5_quad_lift`: General `C₅ ⊠ G` quadratic lifting theorem `|U|² ≤ 5 · α(G ⊠ G)`.
   - `thmC1_alpha_c5_c7c_pow3_ge_19`: Explicit 19-vertex witness certifying `19 ≤ α(C₅ ⊠ (C₇ᶜ)³)`.
   - `thmC1_alpha_c7c_pow6_ge_73` & `thmC1_c7c_lower_73`: Instant 1-line lift `73 ≤ α((C₇ᶜ)⁶)` and `73^(1/6) ≤ Θ(C₇ᶜ)`.
   - `thmC1_c7c_world_record_2044638199` & `thmC1_c7c_strictly_beats_complementLower`:
     Explicit 6-letter `Realisation Letter Letter.sep (strongPowPi C7ᶜ 6)` (`w = [72,67,4,2,0,1,1]`)
     plugged directly into `LayeredSubstLower.lean`'s certified `BPZTables` (`K4a(S3b(S2a^4))`, `d = 1152`),
     proving **`2044638199159922 / 10^15 ≤ Θ(C₇ᶜ)`** and strictly beating `ComplementLower.lean`!
2. **Section 2 — Wedge C WORLD RECORD #2 (`α(C₇³ ⊠ C₅) ≥ 74`, beating `ContinuousTorusAndCatalytic.lean` `73`) & `Thm C2.1`:**
   - `thmC2_alpha_c7_pow3_prod_c5_ge_74`: Explicit 74-vertex witness in `C₇³ ⊠ C₅`.
   - `thmC2_1_quadratic_port_gain`: Exact `S2a` quadratic port-gain identity `(M - b)² + 2 b M = M² + b²`.
3. **Section 3 — Wedge A (`S20-UB1` Closure): `Lemma A1` & Face-Mass `Lemma A3` (`0 sorry`):**
   - `thmA1_lovaszThetaC7_pow_not_nat` & `thmA1_no_indepSet_on_minface`: `∀ d > 0, lovaszThetaC7 ^ d ∉ ℕ`,
     proving NO nonempty independent set of `C₇^d` lies on the Lovász min-face `P_+(C₇^d)`.
   - `thmA3_face_mass_lemma`: Pointwise `p x ≤ ϑ⁻ᵈ`, subset cap `p(S) ≤ |S| ϑ⁻ᵈ`, support lower bound
     `ϑᵈ ≤ |supp p|`, and TV/KL direction-inversion bounds (`1 - |S| ϑ⁻ᵈ ≤ 1 - p(S)` and
     `log(ϑᵈ / |S|) ≤ -log(p(S))`).
4. **Section 4 — Wedge B (`S20-UB2` + `S20-DIAG-2`): `Thm B2.1` (`m = 3`, Arbitrary Field) & `Lemma B3.2` (`0 sorry`):**
   - `thmB2_1_indepZero3_dichotomy`: `⊗`-stable `indep_zero` 3-tensor forces a never-separated pair.
   - `thmB2_1_pairClique3_sliceRank_ge_minrank`: Arbitrary-field (`AlgebraicClosure F`) collapse
     `HasSliceRankLe 3 T k → ∃ M, IsFittingMatrix G M ∧ M.rank ≤ k`, generalizing `HigherOrderPartitionRank.lean`.
   - `thmB3_2_caseIII_uniform_circularity`: `343 · α(A) < 16 · |A| → α(C₇⁴) ≤ 111` via `ℤ₇⁴` averaging.
5. **Section 5 — Wedge D (`S20-LB2` Pushdown-Collapse Suite): `Thms D1.1, D1.2, D1.5 (+ 4K₁), D1.6` (`0 sorry`):**
   - `thmD1_1_cfg_nonperron_cubic`: Resultant algebra, `ℚ`-irreducibility, and IVT root brackets of
     `4 r³ + 100 r² - 180 r - 4027 = 0` (`ρ₁ ∈ (6,7)`, dominating conjugate `β ∈ (-26,-25)`).
   - `thmD1_2_one_counter_collapse`: Exact projection of 1-counter catalytic PDAs to finite-state automata.
   - `thmD1_5_multisymbol_pda_collatz_collapse` & `thmD1_5_4k1_separation_witness`:
     Collatz–Wielandt multi-symbol PDA bound + explicit `4K₁` witness (nilpotent merges, `81` `C₇⁴` words).
   - `thmD1_6_lex_hgamma_nonadj_bound`: Exhaustive `C₇` proof `α(S_U) + α(S_P) ≤ 3` & `α(S_U) · α(S_P) ≤ 2`.
-/

open scoped BigOperators Kronecker
open SimpleGraph ShannonC7

namespace Stage20C1Proto

/-! ## Shared Fast Boolean Checkers on `ZMod 7` and `Fin 5` -/

private def c7CloseNat (a b : ℕ) : Bool :=
  let d := (a + 7 - b % 7) % 7
  d == 0 || d == 1 || d == 6

private def c7cCloseNat (a b : ℕ) : Bool :=
  let d := (a + 7 - b % 7) % 7
  d != 1 && d != 6

private def c5CloseNat (a b : ℕ) : Bool :=
  let d := (a + 5 - b % 5) % 5
  d == 0 || d == 1 || d == 4

private theorem c7CloseNat_iff (a b : ZMod 7) :
    c7CloseNat a.val b.val = true ↔ a = b ∨ C7.Adj a b := by
  revert a b; decide

private theorem c7cCloseNat_iff (a b : ZMod 7) :
    c7cCloseNat a.val b.val = true ↔ a = b ∨ C7ᶜ.Adj a b := by
  revert a b; decide

private theorem c5CloseNat_iff (a b : Fin 5) :
    c5CloseNat a.val b.val = true ↔ a = b ∨ (SimpleGraph.cycleGraph 5).Adj a b := by
  revert a b; decide

private def pairwiseCheck {α : Type*} (r : α → α → Bool) : List α → Bool
  | [] => true
  | x :: xs => xs.all (r x) && pairwiseCheck r xs

private theorem list_pairwise_of_check {α : Type*} {r : α → α → Bool} {P : α → α → Prop}
    (hr : ∀ a b, r a b = true → P a b) :
    ∀ {l : List α}, pairwiseCheck r l = true → l.Pairwise P
  | [], _ => List.Pairwise.nil
  | a :: tl, h => by
    simp only [pairwiseCheck, Bool.and_eq_true, List.all_eq_true] at h
    exact List.pairwise_cons.mpr ⟨fun b hb => hr a b (h.1 b hb), list_pairwise_of_check hr h.2⟩

private def crossCheck {α : Type*} (r : α → α → Bool) (xs ys : List α) : Bool :=
  xs.all fun x => ys.all fun y => r x y

private theorem cross_of_check {α : Type*} {r : α → α → Bool} {P : α → α → Prop}
    (hr : ∀ a b, r a b = true → P a b) {xs ys : List α}
    (h : crossCheck r xs ys = true) :
    ∀ x ∈ xs, ∀ y ∈ ys, P x y := fun x hx y hy =>
  hr x y (List.all_eq_true.mp (List.all_eq_true.mp h x hx) y hy)

private def strongPowPiCongr20 {V W : Type*} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d where
  toFun f i := e (f i)
  invFun g i := e.symm (g i)
  left_inv f := funext fun i => e.symm_apply_apply (f i)
  right_inv g := funext fun i => e.apply_symm_apply (g i)
  map_rel_iff' {f g} := by
    simp only [strongPowPi_adj, ne_eq, funext_iff, not_forall]
    constructor
    · rintro ⟨⟨i, hi⟩, hall⟩
      refine ⟨⟨i, fun h => hi (congrArg e h)⟩, fun j => ?_⟩
      rcases hall j with h | h
      · exact Or.inl (e.injective h)
      · exact Or.inr (e.map_rel_iff.mp h)
    · rintro ⟨⟨i, hi⟩, hall⟩
      refine ⟨⟨i, fun h => hi (e.injective h)⟩, fun j => ?_⟩
      rcases hall j with h | h
      · exact Or.inl (congrArg e h)
      · exact Or.inr (e.map_rel_iff.mpr h)

private def strongPowPiEq20 {V : Type*} {G : SimpleGraph V} {a b : ℕ} (h : a = b) :
    strongPowPi G a ≃g strongPowPi G b where
  toFun f i := f (i.cast h.symm)
  invFun g j := g (j.cast h)
  left_inv f := funext fun j => by cases h; rfl
  right_inv g := funext fun i => by cases h; rfl
  map_rel_iff' {f g} := by subst h; rfl

private def strongPowPiAddEquiv20 {V : Type*} (G : SimpleGraph V) (a b : ℕ) :
    strongPowPi G (a + b) ≃g (strongPowPi G a ⊠ strongPowPi G b) where
  toFun f := (fun i => f (Fin.castAdd b i), fun j => f (Fin.natAdd a j))
  invFun p k := if h : k.val < a then p.1 ⟨k.val, h⟩ else p.2 ⟨k.val - a, by omega⟩
  left_inv f := funext fun k => by
    by_cases h : k.val < a
    · simp [h, Fin.castAdd]
    · simp [h, Fin.natAdd]; congr 1; apply Fin.ext; dsimp; omega
  right_inv p := Prod.ext
    (funext fun i => by simp [Fin.castAdd, i.isLt])
    (funext fun j => by
      have hnot : ¬ (a + j.val < a) := by omega
      simp [Fin.natAdd, hnot])
  map_rel_iff' {f g} := by
    have hiff : ∀ (x y : Fin (a + b) → V),
        (x = y ∨ (strongPowPi G (a + b)).Adj x y) ↔
        ((fun i => x (Fin.castAdd b i), fun j => x (Fin.natAdd a j)) =
         (fun i => y (Fin.castAdd b i), fun j => y (Fin.natAdd a j)) ∨
         (strongPowPi G a ⊠ strongPowPi G b).Adj
           (fun i => x (Fin.castAdd b i), fun j => x (Fin.natAdd a j))
           (fun i => y (Fin.castAdd b i), fun j => y (Fin.natAdd a j))) := by
      intro x y
      rw [eq_or_strongPowPi_adj, eq_or_strongProd_adj, eq_or_strongPowPi_adj, eq_or_strongPowPi_adj]
      constructor
      · intro h; exact ⟨fun i => h _, fun j => h _⟩
      · rintro ⟨h1, h2⟩ k
        by_cases hk : k.val < a
        · simpa [Fin.castAdd] using h1 ⟨k.val, hk⟩
        · have hk2 : k = Fin.natAdd a ⟨k.val - a, by omega⟩ := by
            apply Fin.ext; dsimp [Fin.natAdd]; omega
          rw [hk2]; exact h2 ⟨k.val - a, by omega⟩
    have heq_iff : (f = g) ↔ ((fun i => f (Fin.castAdd b i), fun j => f (Fin.natAdd a j)) =
        (fun i => g (Fin.castAdd b i), fun j => g (Fin.natAdd a j))) := by
      constructor
      · intro h; subst h; rfl
      · intro h
        funext k
        by_cases hk : k.val < a
        · exact congrFun (congrArg Prod.fst h) ⟨k.val, hk⟩
        · have hk2 : k = Fin.natAdd a ⟨k.val - a, by omega⟩ := by
            apply Fin.ext; dsimp [Fin.natAdd]; omega
          rw [hk2]; exact congrFun (congrArg Prod.snd h) ⟨k.val - a, by omega⟩
    constructor
    · intro hadj
      have hne : f ≠ g := fun h => hadj.ne (heq_iff.mp h)
      exact ((hiff f g).mpr (Or.inr hadj)).resolve_left hne
    · intro hadj
      have hne : (fun i => f (Fin.castAdd b i), fun j => f (Fin.natAdd a j)) ≠
          (fun i => g (Fin.castAdd b i), fun j => g (Fin.natAdd a j)) := fun h => hadj.ne (heq_iff.mpr h)
      exact ((hiff f g).mp (Or.inr hadj)).resolve_left hne

/-! ## Section 1: Wedge C WORLD RECORD #1 (`Θ(C₇ᶜ) ≥ 2.044638199159922`) -/

/-- **Wedge C General Quadratic `C₅ ⊠ G` Lifting Theorem (`Zero sorry`):**
For ANY finite simple graph `G` and ANY independent set `U ⊆ V(C₅ ⊠ G)`, the 5 shifted diagonal
sets `S_c = ⋃_{a : Fin 5} P_a × P_{2a + c}` are pairwise disjoint independent sets in `G ⊠ G`
whose cardinalities sum to `U.card ^ 2`, certifying `U.card ^ 2 ≤ 5 * (G ⊠ G).indepNum`! -/
theorem thmC1_c5_quad_lift {V : Type*} [Fintype V] [DecidableEq V] (G : SimpleGraph V)
    (U : Finset (Fin 5 × V))
    (hU : (SimpleGraph.cycleGraph 5 ⊠ G).IsIndepSet (U : Set (Fin 5 × V))) :
    U.card ^ 2 ≤ 5 * (G ⊠ G).indepNum := by
  let P : Fin 5 → Finset V := fun a => (U.filter fun p => p.1 = a).image Prod.snd
  have hmemP : ∀ a x, x ∈ P a ↔ (a, x) ∈ U := by
    intro a x
    simp only [P, Finset.mem_image, Finset.mem_filter, Prod.exists]
    constructor
    · rintro ⟨a', x', ⟨hmem, rfl⟩, rfl⟩; exact hmem
    · intro hmem; exact ⟨a, x, ⟨hmem, rfl⟩, rfl⟩
  have hsumP : ∑ a : Fin 5, (P a).card = U.card := by
    have hcard : ∀ a : Fin 5, (P a).card = (U.filter fun p => p.1 = a).card := fun a =>
      Finset.card_image_of_injOn fun p₁ hp₁ p₂ hp₂ heq =>
        Prod.ext ((Finset.mem_filter.mp hp₁).2.trans (Finset.mem_filter.mp hp₂).2.symm) heq
    simp_rw [hcard]
    simpa using Finset.sum_card_fiberwise_eq_card_filter (s := U) (t := Finset.univ) (g := Prod.fst)
  -- Key C₅ self-complementarity lemma: for distinct a ≠ b : Fin 5, either a ~ b or (2a+c) ~ (2b+c)!
  have hc5_split : ∀ a b c : Fin 5, a ≠ b →
      (SimpleGraph.cycleGraph 5).Adj a b ∨ (SimpleGraph.cycleGraph 5).Adj (2 * a + c) (2 * b + c) := by
    decide
  have hsep_adj : ∀ a b : Fin 5, (SimpleGraph.cycleGraph 5).Adj a b →
      ∀ x ∈ P a, ∀ y ∈ P b, x ≠ y ∧ ¬ G.Adj x y := by
    intro a b hab x hx y hy
    have hxU : (a, x) ∈ U := (hmemP a x).mp hx
    have hyU : (b, y) ∈ U := (hmemP b y).mp hy
    have hne : (a, x) ≠ (b, y) := fun h => hab.ne (congrArg Prod.fst h)
    have hna := hU hxU hyU hne
    have hnot : ¬ (x = y ∨ G.Adj x y) := by
      intro hc
      apply hna
      have heq_or := (eq_or_strongProd_adj (G := SimpleGraph.cycleGraph 5) (H := G)
        (x := (a, x)) (y := (b, y))).mpr ⟨Or.inr hab, hc⟩
      exact heq_or.resolve_left hne
    exact not_or.mp hnot
  have hindP : ∀ a : Fin 5, G.IsIndepSet (P a : Set V) := by
    intro a x hx y hy hxy hadj
    have hxU : (a, x) ∈ U := (hmemP a x).mp (Finset.mem_coe.mp hx)
    have hyU : (a, y) ∈ U := (hmemP a y).mp (Finset.mem_coe.mp hy)
    have hne : (a, x) ≠ (a, y) := fun h => hxy (congrArg Prod.snd h)
    apply hU hxU hyU hne
    exact ((eq_or_strongProd_adj (G := SimpleGraph.cycleGraph 5) (H := G)
      (x := (a, x)) (y := (a, y))).mpr ⟨Or.inl rfl, Or.inr hadj⟩).resolve_left hne
  let S : Fin 5 → Finset (V × V) := fun c =>
    Finset.univ.biUnion fun a : Fin 5 => P a ×ˢ P (2 * a + c)
  have hScard : ∀ c : Fin 5, (S c).card = ∑ a : Fin 5, (P a).card * (P (2 * a + c)).card := by
    intro c
    rw [Finset.card_biUnion]
    · refine Finset.sum_congr rfl fun a _ => Finset.card_product _ _
    · intro a _ b _ hab
      rw [Function.onFun, Finset.disjoint_left]
      intro ⟨x, y⟩ hxa hxb
      simp only [Finset.mem_product] at hxa hxb
      rcases hc5_split a b c hab with h1 | h2
      · exact (hsep_adj a b h1 x hxa.1 x hxb.1).1 rfl
      · exact (hsep_adj (2 * a + c) (2 * b + c) h2 y hxa.2 y hxb.2).1 rfl
  have hSind : ∀ c : Fin 5, (G ⊠ G).IsIndepSet ((S c) : Set (V × V)) := by
    intro c p₁ hp₁ p₂ hp₂ hne hadj
    rcases Finset.mem_biUnion.mp (Finset.mem_coe.mp hp₁) with ⟨a, _, hpa⟩
    rcases Finset.mem_biUnion.mp (Finset.mem_coe.mp hp₂) with ⟨b, _, hpb⟩
    simp only [Finset.mem_product] at hpa hpb
    have hclose := eq_or_strongProd_adj.mp (Or.inr hadj)
    by_cases hab : a = b
    · subst hab
      rcases hclose with ⟨h1, h2⟩
      by_cases hx : p₁.1 = p₂.1
      · have hy : p₁.2 ≠ p₂.2 := fun hy => hne (Prod.ext hx hy)
        rcases h2 with heq | hadj2
        · exact hy heq
        · exact hindP (2 * a + c) hpa.2 hpb.2 hy hadj2
      · rcases h1 with heq | hadj1
        · exact hx heq
        · exact hindP a hpa.1 hpb.1 hx hadj1
    · rcases hc5_split a b c hab with h1 | h2
      · have hs := hsep_adj a b h1 p₁.1 hpa.1 p₂.1 hpb.1
        exact hclose.1.elim hs.1 hs.2
      · have hs := hsep_adj (2 * a + c) (2 * b + c) h2 p₁.2 hpa.2 p₂.2 hpb.2
        exact hclose.2.elim hs.1 hs.2
  have hsum_eq : ∑ c : Fin 5, (S c).card = U.card ^ 2 := by
    simp_rw [hScard]
    rw [Finset.sum_comm]
    have hinner : ∀ a : Fin 5, ∑ c : Fin 5, (P a).card * (P (2 * a + c)).card = (P a).card * U.card := by
      intro a
      rw [← Finset.mul_sum]
      congr 1
      have hbi : ∑ c : Fin 5, (P (2 * a + c)).card = ∑ b : Fin 5, (P b).card :=
        Fintype.sum_equiv (Equiv.addLeft (2 * a)) _ _ (fun _ => rfl)
      rw [hbi, hsumP]
    simp_rw [hinner, ← Finset.sum_mul, hsumP, sq]
  have hsum_le : ∑ c : Fin 5, (S c).card ≤ 5 * (G ⊠ G).indepNum := by
    calc ∑ c : Fin 5, (S c).card
        ≤ ∑ _c : Fin 5, (G ⊠ G).indepNum := Finset.sum_le_sum fun c _ => (hSind c).card_le_indepNum
      _ = 5 * (G ⊠ G).indepNum := by simp
  omega

/-! ### Record #1a & #1b: 19-vertex `C₅ ⊠ (C₇ᶜ)³` → 73-vertex `(C₇ᶜ)⁶` (`2.044343219`) -/

private def c5c7c3List : List (ℕ × (ℕ × ℕ × ℕ)) :=
  [(3, (0,1,1)), (4, (6,3,3)), (2, (6,6,2)), (3, (2,2,3)), (1, (0,4,6)),
   (4, (4,3,2)), (2, (1,0,4)), (1, (5,6,0)), (0, (5,3,1)), (2, (1,6,1)),
   (0, (4,4,5)), (4, (3,2,3)), (1, (4,5,3)), (0, (6,4,4)), (3, (5,1,2)),
   (1, (2,5,2)), (2, (3,0,5)), (3, (0,2,4)), (0, (3,5,2))]

private def c5c7c3SepBool (p q : ℕ × (ℕ × ℕ × ℕ)) : Bool :=
  !(c5CloseNat p.1 q.1 && c7cCloseNat p.2.1 q.2.1 &&
    c7cCloseNat p.2.2.1 q.2.2.1 && c7cCloseNat p.2.2.2 q.2.2.2)

private theorem c5c7c3_ok : pairwiseCheck c5c7c3SepBool c5c7c3List = true := rfl

private theorem c5c7c3_bounds :
    (c5c7c3List.all fun p => p.1 < 5 && p.2.1 < 7 && p.2.2.1 < 7 && p.2.2.2 < 7) = true := rfl

private def toC5C7c3 (p : ℕ × (ℕ × ℕ × ℕ)) : Fin 5 × (Fin 3 → ZMod 7) :=
  (Fin.ofNat 5 p.1, ![((p.2.1 : ℕ) : ZMod 7), ((p.2.2.1 : ℕ) : ZMod 7), ((p.2.2.2 : ℕ) : ZMod 7)])

/-- **Wedge C Record #1a (`Zero sorry`):** `19 ≤ α(C₅ ⊠ (C₇ᶜ)³)`. -/
theorem thmC1_alpha_c5_c7c_pow3_ge_19 :
    19 ≤ (SimpleGraph.cycleGraph 5 ⊠ strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3).indepNum := by
  have hpw := list_pairwise_of_check (r := c5c7c3SepBool) (P := fun p q => c5c7c3SepBool p q = true)
    (fun _ _ h => h) c5c7c3_ok
  have hbd : ∀ p ∈ c5c7c3List, p.1 < 5 ∧ p.2.1 < 7 ∧ p.2.2.1 < 7 ∧ p.2.2.2 < 7 := by
    intro p hp
    have h := List.all_eq_true.mp c5c7c3_bounds p hp
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    exact ⟨h.1.1.1, h.1.1.2, h.1.2, h.2⟩
  have hnotclose : ∀ p ∈ c5c7c3List, ∀ q ∈ c5c7c3List, c5c7c3SepBool p q = true →
      toC5C7c3 p ≠ toC5C7c3 q ∧ ¬ (SimpleGraph.cycleGraph 5 ⊠ strongPowPi C7ᶜ 3).Adj (toC5C7c3 p) (toC5C7c3 q) := by
    intro p hp q hq hsep
    rcases hbd p hp with ⟨hp0, hp1, hp2, hp3⟩
    rcases hbd q hq with ⟨hq0, hq1, hq2, hq3⟩
    have hc : ¬ (toC5C7c3 p = toC5C7c3 q ∨
        (SimpleGraph.cycleGraph 5 ⊠ strongPowPi C7ᶜ 3).Adj (toC5C7c3 p) (toC5C7c3 q)) := by
      intro h
      rw [eq_or_strongProd_adj] at h
      rcases h with ⟨h5, h3⟩
      have h5b : c5CloseNat p.1 q.1 = true := by
        have hv1 : (Fin.ofNat 5 p.1).val = p.1 := Nat.mod_eq_of_lt hp0
        have hv2 : (Fin.ofNat 5 q.1).val = q.1 := Nat.mod_eq_of_lt hq0
        rw [← hv1, ← hv2]
        exact (c5CloseNat_iff _ _).mpr h5
      have hcoord : ∀ i : Fin 3, (toC5C7c3 p).2 i = (toC5C7c3 q).2 i ∨
          C7ᶜ.Adj ((toC5C7c3 p).2 i) ((toC5C7c3 q).2 i) := by
        intro i
        rcases h3 with heq | hadj
        · exact Or.inl (congrFun heq i)
        · exact ((strongPowPi_adj C7ᶜ 3 _ _).mp hadj).2 i
      have hb1 : c7cCloseNat p.2.1 q.2.1 = true := by
        have hv1 : ((p.2.1 : ℕ) : ZMod 7).val = p.2.1 := ZMod.val_natCast_of_lt hp1
        have hv2 : ((q.2.1 : ℕ) : ZMod 7).val = q.2.1 := ZMod.val_natCast_of_lt hq1
        rw [← hv1, ← hv2]
        exact (c7cCloseNat_iff _ _).mpr (hcoord 0)
      have hb2 : c7cCloseNat p.2.2.1 q.2.2.1 = true := by
        have hv1 : ((p.2.2.1 : ℕ) : ZMod 7).val = p.2.2.1 := ZMod.val_natCast_of_lt hp2
        have hv2 : ((q.2.2.1 : ℕ) : ZMod 7).val = q.2.2.1 := ZMod.val_natCast_of_lt hq2
        rw [← hv1, ← hv2]
        exact (c7cCloseNat_iff _ _).mpr (hcoord 1)
      have hb3 : c7cCloseNat p.2.2.2 q.2.2.2 = true := by
        have hv1 : ((p.2.2.2 : ℕ) : ZMod 7).val = p.2.2.2 := ZMod.val_natCast_of_lt hp3
        have hv2 : ((q.2.2.2 : ℕ) : ZMod 7).val = q.2.2.2 := ZMod.val_natCast_of_lt hq3
        rw [← hv1, ← hv2]
        exact (c7cCloseNat_iff _ _).mpr (hcoord 2)
      simp [c5c7c3SepBool, h5b, hb1, hb2, hb3] at hsep
    exact not_or.mp hc
  let L := c5c7c3List.map toC5C7c3
  have hL_nd : L.Nodup := by
    have hpw' : c5c7c3List.Pairwise fun p q => toC5C7c3 p ≠ toC5C7c3 q := by
      have hsub := hpw.imp_of_mem fun {p q} hp hq hsep => (hnotclose p hp q hq hsep).1
      exact hsub
    exact List.pairwise_map.mpr hpw'
  have hL_ind : (SimpleGraph.cycleGraph 5 ⊠ strongPowPi C7ᶜ 3).IsIndepSet (L.toFinset : Set _) := by
    have hpw_na : L.Pairwise fun u v => ¬ (SimpleGraph.cycleGraph 5 ⊠ strongPowPi C7ᶜ 3).Adj u v :=
      List.pairwise_map.mpr (hpw.imp_of_mem fun {p q} hp hq hsep => (hnotclose p hp q hq hsep).2)
    exact isIndepSet_of_pairwise hpw_na
  have hcard : 19 ≤ (SimpleGraph.cycleGraph 5 ⊠ strongPowPi C7ᶜ 3).indepNum := by
    have hlen : L.toFinset.card = 19 := by rw [List.toFinset_card_of_nodup hL_nd]; rfl
    rw [← hlen]
    exact hL_ind.card_le_indepNum
  have hiso : (SimpleGraph.cycleGraph 5 ⊠ strongPowPi C7ᶜ 3) ≃g
      (SimpleGraph.cycleGraph 5 ⊠ strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3) :=
    strongProdCongr (RelIso.refl _) (strongPowPiCongr20 (isoCompl c7IsoCycleGraph) 3)
  rw [← iso_indepNum_eq hiso]
  exact hcard

/-- **Wedge C Record #1b (`Zero sorry`):** Immediate 1-line quadratic lift via `thmC1_c5_quad_lift`:
`19² = 361 ≤ 5 · α((C₇ᶜ)⁶) ⇒ 73 ≤ α((C₇ᶜ)⁶)`! -/
theorem thmC1_alpha_c7c_pow6_ge_73 :
    73 ≤ (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 6).indepNum := by
  obtain ⟨U, hUind, hUcard⟩ :=
    (SimpleGraph.cycleGraph 5 ⊠ strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3).exists_isNIndepSet_indepNum
  have h19 : 19 ≤ U.card := hUcard ▸ thmC1_alpha_c5_c7c_pow3_ge_19
  have hsq : U.card ^ 2 ≤ 5 * (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3 ⊠
      strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3).indepNum :=
    thmC1_c5_quad_lift (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3) U hUind
  have hiso : (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3 ⊠
      strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 3).indepNum =
      (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 6).indepNum := by
    have e := strongPowPiAddEquiv20 (SimpleGraph.cycleGraph 7)ᶜ 3 3
    exact iso_indepNum_eq e.symm
  rw [hiso] at hsq
  nlinarith

/-- Direct 6D capacity bound: `73^(1/6) ≤ Θ(C₇ᶜ)` (`2.044343219 > 2.036699207`). -/
theorem thmC1_c7c_lower_73 :
    (73 : ℝ) ^ (1 / 6 : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ := by
  calc (73 : ℝ) ^ (1 / 6 : ℝ)
      ≤ ((strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 6).indepNum : ℝ) ^ (1 / 6 : ℝ) :=
        Real.rpow_le_rpow (by positivity) (by exact_mod_cast thmC1_alpha_c7c_pow6_ge_73) (by positivity)
    _ ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ := by
        rw [← strongPow_indepNum_eq_pi]
        exact le_csSup (shannonSet_bddAbove _) ⟨6, by decide, rfl⟩

/-! ### CHAMPION WORLD RECORD: `(C₇ᶜ)⁶` `H₆` `Realisation` + `BPZTables` (`d = 1152`) → `2.044638199159922`! -/

private abbrev Vec6N := ℕ × ℕ × ℕ × ℕ × ℕ × ℕ

private def vec6SepC7c (u v : Vec6N) : Bool :=
  !(c7cCloseNat u.1 v.1 && c7cCloseNat u.2.1 v.2.1 &&
    c7cCloseNat u.2.2.1 v.2.2.1 && c7cCloseNat u.2.2.2.1 v.2.2.2.1 &&
    c7cCloseNat u.2.2.2.2.1 v.2.2.2.2.1 && c7cCloseNat u.2.2.2.2.2 v.2.2.2.2.2)

private def vec6InRange (u : Vec6N) : Bool :=
  u.1 < 7 && u.2.1 < 7 && u.2.2.1 < 7 && u.2.2.2.1 < 7 && u.2.2.2.2.1 < 7 && u.2.2.2.2.2 < 7

private def vec6ToPi (u : Vec6N) : Fin 6 → ZMod 7 :=
  ![((u.1 : ℕ) : ZMod 7), ((u.2.1 : ℕ) : ZMod 7), ((u.2.2.1 : ℕ) : ZMod 7),
    ((u.2.2.2.1 : ℕ) : ZMod 7), ((u.2.2.2.2.1 : ℕ) : ZMod 7), ((u.2.2.2.2.2 : ℕ) : ZMod 7)]

private theorem vec6SepC7c_sound {u v : Vec6N} (hu : vec6InRange u = true)
    (hv : vec6InRange v = true) (hsep : vec6SepC7c u v = true) :
    ¬ (vec6ToPi u = vec6ToPi v ∨ (strongPowPi C7ᶜ 6).Adj (vec6ToPi u) (vec6ToPi v)) := by
  simp only [vec6InRange, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  intro hc
  have hcoord : ∀ i : Fin 6, vec6ToPi u i = vec6ToPi v i ∨ C7ᶜ.Adj (vec6ToPi u i) (vec6ToPi v i) := by
    intro i
    rcases hc with heq | hadj
    · exact Or.inl (congrFun heq i)
    · exact ((strongPowPi_adj C7ᶜ 6 _ _).mp hadj).2 i
  have hb : ∀ (a b : ℕ) (ha : a < 7) (hb : b < 7),
      (((a : ℕ) : ZMod 7) = ((b : ℕ) : ZMod 7) ∨ C7ᶜ.Adj ((a : ℕ) : ZMod 7) ((b : ℕ) : ZMod 7)) →
      c7cCloseNat a b = true := by
    intro a b ha hb h
    rw [← ZMod.val_natCast_of_lt ha, ← ZMod.val_natCast_of_lt hb]
    exact (c7cCloseNat_iff _ _).mpr h
  have h0 := hb _ _ hu.1.1.1.1.1 hv.1.1.1.1.1 (hcoord 0)
  have h1 := hb _ _ hu.1.1.1.1.2 hv.1.1.1.1.2 (hcoord 1)
  have h2 := hb _ _ hu.1.1.1.2 hv.1.1.1.2 (hcoord 2)
  have h3 := hb _ _ hu.1.1.2 hv.1.1.2 (hcoord 3)
  have h4 := hb _ _ hu.1.2 hv.1.2 (hcoord 4)
  have h5 := hb _ _ hu.2 hv.2 (hcoord 5)
  simp [vec6SepC7c, h0, h1, h2, h3, h4, h5] at hsep

private def champB : List Vec6N :=
  [(5,(3,(1,(0,(4,6))))), (5,(3,(1,(5,(6,0))))), (5,(3,(1,(4,(5,3))))), (5,(3,(1,(2,(5,2))))),
   (4,(4,(5,(0,(4,6))))), (4,(4,(5,(5,(6,0))))), (4,(4,(5,(4,(5,3))))), (4,(4,(5,(2,(5,2))))),
   (6,(4,(4,(0,(4,6))))), (6,(4,(4,(5,(6,0))))), (6,(4,(4,(4,(5,3))))), (6,(4,(4,(2,(5,2))))),
   (3,(5,(2,(0,(4,6))))), (3,(5,(2,(5,(6,0))))), (3,(5,(2,(4,(5,3))))), (3,(5,(2,(2,(5,2))))),
   (0,(4,(6,(0,(1,1))))), (0,(4,(6,(2,(2,3))))), (0,(4,(6,(5,(1,2))))), (0,(4,(6,(0,(2,4))))),
   (5,(6,(0,(0,(1,1))))), (5,(6,(0,(2,(2,3))))), (5,(6,(0,(5,(1,2))))), (5,(6,(0,(0,(2,4))))),
   (4,(5,(3,(0,(1,1))))), (4,(5,(3,(2,(2,3))))), (4,(5,(3,(5,(1,2))))), (4,(5,(3,(0,(2,4))))),
   (2,(5,(2,(0,(1,1))))), (2,(5,(2,(2,(2,3))))), (2,(5,(2,(5,(1,2))))), (2,(5,(2,(0,(2,4))))),
   (6,(6,(2,(5,(3,1))))), (6,(6,(2,(4,(4,5))))), (6,(6,(2,(3,(5,2))))), (1,(0,(4,(5,(3,1))))),
   (1,(0,(4,(4,(4,5))))), (1,(0,(4,(6,(4,4))))), (1,(0,(4,(3,(5,2))))), (1,(6,(1,(5,(3,1))))),
   (1,(6,(1,(4,(4,5))))), (1,(6,(1,(6,(4,4))))), (1,(6,(1,(3,(5,2))))), (3,(0,(5,(5,(3,1))))),
   (3,(0,(5,(4,(4,5))))), (3,(0,(5,(6,(4,4))))), (3,(0,(5,(3,(5,2))))), (0,(1,(1,(6,(6,2))))),
   (0,(1,(1,(1,(0,4))))), (0,(1,(1,(1,(6,1))))), (0,(1,(1,(3,(0,5))))), (2,(2,(3,(6,(6,2))))),
   (2,(2,(3,(1,(0,4))))), (2,(2,(3,(1,(6,1))))), (2,(2,(3,(3,(0,5))))), (5,(1,(2,(6,(6,2))))),
   (5,(1,(2,(1,(0,4))))), (5,(1,(2,(1,(6,1))))), (5,(1,(2,(3,(0,5))))), (0,(2,(4,(6,(6,2))))),
   (0,(2,(4,(1,(0,4))))), (0,(2,(4,(1,(6,1))))), (0,(2,(4,(3,(0,5))))), (6,(3,(3,(6,(3,3))))),
   (6,(3,(3,(4,(3,2))))), (6,(3,(3,(3,(2,3))))), (4,(3,(2,(6,(3,3))))), (4,(3,(2,(4,(3,2))))),
   (4,(3,(2,(3,(2,3))))), (3,(2,(3,(6,(3,3))))), (3,(2,(3,(4,(3,2))))), (3,(2,(3,(3,(2,3)))))]

private def champN : List Vec6N :=
  [(5,(6,(3,(0,(4,6))))), (5,(6,(3,(5,(6,0))))), (5,(6,(3,(4,(5,3))))), (5,(6,(3,(2,(5,2))))),
   (6,(0,(0,(0,(4,6))))), (6,(0,(0,(5,(6,0))))), (6,(0,(0,(4,(5,3))))), (6,(0,(0,(2,(5,2))))),
   (4,(0,(6,(0,(4,6))))), (4,(0,(6,(5,(6,0))))), (4,(0,(6,(4,(5,3))))), (4,(0,(6,(2,(5,2))))),
   (0,(1,(4,(0,(4,6))))), (0,(1,(4,(5,(6,0))))), (0,(1,(4,(4,(5,3))))), (0,(1,(4,(2,(5,2))))),
   (3,(0,(1,(0,(1,1))))), (3,(0,(1,(2,(2,3))))), (3,(0,(1,(5,(1,2))))), (3,(0,(1,(0,(2,4))))),
   (5,(2,(2,(0,(1,1))))), (5,(2,(2,(2,(2,3))))), (5,(2,(2,(5,(1,2))))), (5,(2,(2,(0,(2,4))))),
   (6,(1,(5,(0,(1,1))))), (6,(1,(5,(2,(2,3))))), (6,(1,(5,(5,(1,2))))), (6,(1,(5,(0,(2,4))))),
   (1,(1,(4,(0,(1,1))))), (1,(1,(4,(2,(2,3))))), (1,(1,(4,(5,(1,2))))), (1,(1,(4,(0,(2,4))))),
   (4,(2,(4,(5,(3,1))))), (4,(2,(4,(4,(4,5))))), (4,(2,(4,(3,(5,2))))), (2,(3,(6,(5,(3,1))))),
   (2,(3,(6,(4,(4,5))))), (2,(3,(6,(3,(5,2))))), (2,(2,(3,(5,(3,1))))), (2,(2,(3,(4,(4,5))))),
   (2,(2,(3,(6,(4,4))))), (2,(2,(3,(3,(5,2))))), (0,(3,(0,(5,(3,1))))), (0,(3,(0,(4,(4,5))))),
   (0,(3,(0,(3,(5,2))))), (3,(4,(3,(6,(6,2))))), (3,(4,(3,(1,(0,4))))), (3,(4,(3,(1,(6,1))))),
   (3,(4,(3,(3,(0,5))))), (1,(5,(5,(3,(0,5))))), (5,(4,(4,(6,(6,2))))), (5,(4,(4,(1,(0,4))))),
   (5,(4,(4,(1,(6,1))))), (5,(4,(4,(3,(0,5))))), (3,(5,(6,(6,(6,2))))), (3,(5,(6,(1,(0,4))))),
   (3,(5,(6,(1,(6,1))))), (3,(5,(6,(3,(0,5))))), (4,(6,(5,(6,(3,3))))), (4,(6,(5,(4,(3,2))))),
   (4,(6,(5,(3,(2,3))))), (6,(6,(4,(6,(3,3))))), (6,(6,(4,(4,(3,2))))), (6,(6,(4,(3,(2,3))))),
   (0,(5,(5,(6,(3,3))))), (0,(5,(5,(4,(3,2))))), (0,(5,(5,(3,(2,3)))))]

private def champA : List Vec6N :=
  [(0,(3,(0,(6,(4,4))))), (1,(5,(5,(6,(6,2))))), (1,(5,(5,(1,(0,4))))), (1,(5,(5,(1,(6,1)))))]

private def champD : List Vec6N :=
  [(4,(2,(4,(6,(4,4))))), (2,(3,(6,(6,(4,4)))))]

private def champH : List Vec6N := [(6,(6,(2,(6,(4,4)))))]
private def champV : List Vec6N := [(4,(1,(0,(6,(4,4)))))]

private def champList : Letter → List Vec6N
  | .B => champB | .N => champN | .A => champA | .D => champD
  | .O => []     | .H => champH | .V => champV

private def champAllOkBool : Bool :=
  Letter.allList.all (fun a => (champList a).all vec6InRange && pairwiseCheck vec6SepC7c (champList a)) &&
  Letter.allList.all (fun a => Letter.allList.all fun b =>
    !(Letter.sep a b) || crossCheck vec6SepC7c (champList a) (champList b))

private theorem champ_all_ok : champAllOkBool = true := rfl

private def champRealisation : Realisation Letter Letter.sep (strongPowPi C7ᶜ 6) where
  P a := ((champList a).map vec6ToPi).toFinset
  hindep a := by
    have htop := (Bool.and_eq_true _ _).mp champ_all_ok
    have ha := (Bool.and_eq_true _ _).mp (List.all_eq_true.mp htop.1 a (Letter.mem_allList a))
    have hrng : ∀ u ∈ champList a, vec6InRange u = true := List.all_eq_true.mp ha.1
    have hpw := list_pairwise_of_check (r := vec6SepC7c) (P := fun u v => vec6SepC7c u v = true)
      (fun _ _ h => h) ha.2
    have hna : ((champList a).map vec6ToPi).Pairwise fun x y => ¬ (strongPowPi C7ᶜ 6).Adj x y :=
      List.pairwise_map.mpr (hpw.imp_of_mem fun {u v} hu hv hs =>
        (not_or.mp (vec6SepC7c_sound (hrng u hu) (hrng v hv) hs)).2)
    exact isIndepSet_of_pairwise hna
  hsep a b hab x hx y hy := by
    have htop := (Bool.and_eq_true _ _).mp champ_all_ok
    have ha := (Bool.and_eq_true _ _).mp (List.all_eq_true.mp htop.1 a (Letter.mem_allList a))
    have hb := (Bool.and_eq_true _ _).mp (List.all_eq_true.mp htop.1 b (Letter.mem_allList b))
    have hab_c := List.all_eq_true.mp (List.all_eq_true.mp htop.2 a (Letter.mem_allList a)) b (Letter.mem_allList b)
    simp only [hab, Bool.not_true, Bool.false_or] at hab_c
    rcases List.mem_map.mp (List.mem_toFinset.mp hx) with ⟨u, hu, rfl⟩
    rcases List.mem_map.mp (List.mem_toFinset.mp hy) with ⟨v, hv, rfl⟩
    exact vec6SepC7c_sound (List.all_eq_true.mp ha.1 u hu) (List.all_eq_true.mp hb.1 v hv)
      (cross_of_check (r := vec6SepC7c) (P := fun p q => vec6SepC7c p q = true) (fun _ _ h => h) hab_c u hu v hv)

private theorem champRealisation_w (a : Letter) :
    champRealisation.w a = (champList a).length := by
  have htop := (Bool.and_eq_true _ _).mp champ_all_ok
  have ha := (Bool.and_eq_true _ _).mp (List.all_eq_true.mp htop.1 a (Letter.mem_allList a))
  have hrng : ∀ u ∈ champList a, vec6InRange u = true := List.all_eq_true.mp ha.1
  have hpw := list_pairwise_of_check (r := vec6SepC7c) (P := fun u v => vec6SepC7c u v = true)
    (fun _ _ h => h) ha.2
  have hnd : ((champList a).map vec6ToPi).Nodup :=
    List.pairwise_map.mpr (hpw.imp_of_mem fun {u v} hu hv hs =>
      (not_or.mp (vec6SepC7c_sound (hrng u hu) (hrng v hv) hs)).1)
  change ((champList a).map vec6ToPi).toFinset.card = (champList a).length
  rw [List.toFinset_card_of_nodup hnd, List.length_map]

private def champR0 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 6) := champRealisation
private def champR1 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 12) :=
  (Realisation.multiSubst (fun _ : Fin 2 => 6) (fun _ => champR0) BPZTables.S2a).mapIso
    (strongPowPiEq20 (by decide : (∑ _ : Fin 2, 6) = 12))
private def champR2 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 24) :=
  (Realisation.multiSubst (fun _ : Fin 2 => 12) (fun _ => champR1) BPZTables.S2a).mapIso
    (strongPowPiEq20 (by decide : (∑ _ : Fin 2, 12) = 24))
private def champR3 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 48) :=
  (Realisation.multiSubst (fun _ : Fin 2 => 24) (fun _ => champR2) BPZTables.S2a).mapIso
    (strongPowPiEq20 (by decide : (∑ _ : Fin 2, 24) = 48))
private def champR4 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 96) :=
  (Realisation.multiSubst (fun _ : Fin 2 => 48) (fun _ => champR3) BPZTables.S2a).mapIso
    (strongPowPiEq20 (by decide : (∑ _ : Fin 2, 48) = 96))
private def champR5 : Realisation Letter Letter.sep (strongPowPi C7ᶜ 288) :=
  (Realisation.multiSubst (fun _ : Fin 3 => 96) (fun _ => champR4) BPZTables.S3b).mapIso
    (strongPowPiEq20 (by decide : (∑ _ : Fin 3, 96) = 288))

private def bpzStepW {q : ℕ} (w : Letter → ℕ) (T : Letter → List (Fin q → Letter)) (a : Letter) : ℕ :=
  ((T a).map fun x => ∏ i : Fin q, w (x i)).sum

private def champW0 : Letter → ℕ
  | .B => 72 | .N => 67 | .A => 4 | .D => 2 | .O => 0 | .H => 1 | .V => 1

private def champW1 : Letter → ℕ := bpzStepW champW0 BPZTables.T2aList
private def champW2 : Letter → ℕ := bpzStepW champW1 BPZTables.T2aList
private def champW3 : Letter → ℕ := bpzStepW champW2 BPZTables.T2aList
private def champW4 : Letter → ℕ := bpzStepW champW3 BPZTables.T2aList
private def champW5 : Letter → ℕ := bpzStepW champW4 BPZTables.T3bList

private def champM1152 : ℕ :=
  (BPZTables.C4aList.map fun x => ∏ i : Fin 4, champW5 (x i)).sum

private theorem champR0_w (a : Letter) : champR0.w a = champW0 a := by
  rw [champR0, champRealisation_w]; cases a <;> rfl

private theorem champR1_w (a : Letter) : champR1.w a = champW1 a := by
  simp only [champR1, Realisation.w_mapIso, BPZTables.S2a, w_multiSubst_ofLists, champR0_w,
    champW1, bpzStepW]

private theorem champR2_w (a : Letter) : champR2.w a = champW2 a := by
  simp only [champR2, Realisation.w_mapIso, BPZTables.S2a, w_multiSubst_ofLists, champR1_w,
    champW2, bpzStepW]

private theorem champR3_w (a : Letter) : champR3.w a = champW3 a := by
  simp only [champR3, Realisation.w_mapIso, BPZTables.S2a, w_multiSubst_ofLists, champR2_w,
    champW3, bpzStepW]

private theorem champR4_w (a : Letter) : champR4.w a = champW4 a := by
  simp only [champR4, Realisation.w_mapIso, BPZTables.S2a, w_multiSubst_ofLists, champR3_w,
    champW4, bpzStepW]

private theorem champR5_w (a : Letter) : champR5.w a = champW5 a := by
  simp only [champR5, Realisation.w_mapIso, BPZTables.S3b, w_multiSubst_ofLists, champR4_w,
    champW5, bpzStepW]

theorem champM1152_le_indepNum :
    champM1152 ≤ (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 1152).indepNum := by
  have h1 := le_indepNum_multiCode_ofList (G := C7ᶜ) (e := fun _ : Fin 4 => 288)
    (R := fun _ => champR5) BPZTables.C4aList BPZTables.C4a_ok
  simp_rw [champR5_w] at h1
  have hsum : (∑ _i : Fin 4, 288) = 1152 := by decide
  have heq : (strongPowPi C7ᶜ (∑ _i : Fin 4, 288)).indepNum =
      (strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 1152).indepNum := by
    rw [hsum]
    exact iso_indepNum_eq (strongPowPiCongr20 (isoCompl c7IsoCycleGraph) 1152)
  rwa [← heq]

def c7cWorldRecNum : ℕ := 2044638199159922
def c7cWorldRecDen : ℕ := 1000000000000000

set_option exponentiation.threshold 4096 in
private theorem champM1152_pow_le :
    c7cWorldRecNum ^ 1152 ≤ c7cWorldRecDen ^ 1152 * champM1152 :=
  nat_pow_le_of_ble rfl

/-- **STAGE 20 WORLD RECORD (`Zero sorry`, `Zero native_decide`):**
Pure-kernel Lean 4 certification of
`2.044638199159922 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ`,
shattering `ComplementLower.lean` (`2.036699207167477`) by **`+0.007938992`**! -/
theorem thmC1_c7c_world_record_2044638199 :
    (c7cWorldRecNum : ℝ) / (c7cWorldRecDen : ℝ) ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ :=
  le_shannonCapacity_of_nat_pow_pi (by decide) (by decide) champM1152_le_indepNum champM1152_pow_le

/-- Strictly beats `ComplementLower.lean`'s certified frontier (`2.036699207167477`). -/
theorem thmC1_c7c_strictly_beats_complementLower :
    (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) <
      shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ := by
  have hlt : (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) <
      (c7cWorldRecNum : ℝ) / (c7cWorldRecDen : ℝ) := by
    norm_num [c7_compl_lower_num, c7_compl_lower_den, c7cWorldRecNum, c7cWorldRecDen]
  exact lt_of_lt_of_le hlt thmC1_c7c_world_record_2044638199

/-! ## Section 2: Wedge C WORLD RECORD #2 (`α(C₇³ ⊠ C₅) ≥ 74`) & `Theorem C2.1` -/

private def c7pow3C5List : List ((ℕ × ℕ × ℕ) × ℕ) :=
  [((4,0,3), 3), ((5,1,6), 4), ((5,2,4), 4), ((4,3,3), 2), ((0,6,3), 2),
   ((0,0,1), 1), ((5,3,2), 4), ((0,1,3), 2), ((6,5,2), 0), ((6,3,3), 2),
   ((4,5,0), 4), ((6,1,1), 3), ((5,1,3), 1), ((0,3,2), 4), ((2,2,1), 1),
   ((0,1,6), 0), ((6,3,6), 0), ((1,2,5), 3), ((3,5,3), 2), ((4,4,4), 0),
   ((5,5,6), 1), ((3,4,6), 1), ((3,4,1), 2), ((1,3,6), 1), ((3,6,4), 0),
   ((2,1,6), 1), ((1,6,0), 4), ((2,3,4), 0), ((5,4,5), 3), ((1,1,2), 4),
   ((0,3,0), 3), ((0,2,1), 1), ((1,4,1), 1), ((5,3,0), 3), ((3,0,0), 4),
   ((1,5,4), 0), ((5,1,1), 0), ((2,6,6), 1), ((1,6,2), 4), ((6,6,5), 4),
   ((3,2,2), 4), ((4,2,6), 1), ((4,1,1), 2), ((0,5,6), 1), ((0,2,4), 0),
   ((3,2,0), 4), ((6,5,0), 4), ((3,3,5), 3), ((2,2,3), 2), ((3,0,2), 0),
   ((4,6,5), 3), ((3,1,5), 3), ((5,5,3), 3), ((3,1,4), 0), ((6,5,1), 2),
   ((4,6,1), 2), ((2,4,0), 4), ((2,6,1), 2), ((1,0,4), 0), ((5,6,4), 1),
   ((6,0,3), 4), ((6,0,6), 2), ((4,0,6), 1), ((1,4,3), 2), ((6,4,4), 0),
   ((2,0,3), 2), ((5,3,1), 1), ((0,4,5), 3), ((6,2,5), 2), ((4,5,2), 0),
   ((2,4,2), 4), ((1,1,0), 3), ((2,5,5), 3), ((1,0,5), 3)]

private def c7pow3C5SepBool (p q : (ℕ × ℕ × ℕ) × ℕ) : Bool :=
  !(c7CloseNat p.1.1 q.1.1 && c7CloseNat p.1.2.1 q.1.2.1 &&
    c7CloseNat p.1.2.2 q.1.2.2 && c5CloseNat p.2 q.2)

private theorem c7pow3C5_ok : pairwiseCheck c7pow3C5SepBool c7pow3C5List = true := rfl

private theorem c7pow3C5_bounds :
    (c7pow3C5List.all fun p => p.1.1 < 7 && p.1.2.1 < 7 && p.1.2.2 < 7 && p.2 < 5) = true := rfl

private def toC7pow3C5 (p : (ℕ × ℕ × ℕ) × ℕ) : (Fin 3 → ZMod 7) × Fin 5 :=
  (![((p.1.1 : ℕ) : ZMod 7), ((p.1.2.1 : ℕ) : ZMod 7), ((p.1.2.2 : ℕ) : ZMod 7)], Fin.ofNat 5 p.2)

/-- **Wedge C Record #2 (`Zero sorry`, `Zero native_decide`):**
`74 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5).indepNum`,
strictly beating `ContinuousTorusAndCatalytic.lean`'s certified `73`! -/
theorem thmC2_alpha_c7_pow3_prod_c5_ge_74 :
    74 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5).indepNum := by
  have hpw := list_pairwise_of_check (r := c7pow3C5SepBool) (P := fun p q => c7pow3C5SepBool p q = true)
    (fun _ _ h => h) c7pow3C5_ok
  have hbd : ∀ p ∈ c7pow3C5List, p.1.1 < 7 ∧ p.1.2.1 < 7 ∧ p.1.2.2 < 7 ∧ p.2 < 5 := by
    intro p hp
    have h := List.all_eq_true.mp c7pow3C5_bounds p hp
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    exact ⟨h.1.1.1, h.1.1.2, h.1.2, h.2⟩
  have hnotclose : ∀ p ∈ c7pow3C5List, ∀ q ∈ c7pow3C5List, c7pow3C5SepBool p q = true →
      toC7pow3C5 p ≠ toC7pow3C5 q ∧ ¬ (strongPowPi C7 3 ⊠ SimpleGraph.cycleGraph 5).Adj (toC7pow3C5 p) (toC7pow3C5 q) := by
    intro p hp q hq hsep
    rcases hbd p hp with ⟨hp0, hp1, hp2, hp3⟩
    rcases hbd q hq with ⟨hq0, hq1, hq2, hq3⟩
    have hc : ¬ (toC7pow3C5 p = toC7pow3C5 q ∨
        (strongPowPi C7 3 ⊠ SimpleGraph.cycleGraph 5).Adj (toC7pow3C5 p) (toC7pow3C5 q)) := by
      intro h
      rw [eq_or_strongProd_adj] at h
      rcases h with ⟨h3, h5⟩
      have h5b : c5CloseNat p.2 q.2 = true := by
        rw [← Nat.mod_eq_of_lt hp3, ← Nat.mod_eq_of_lt hq3]
        exact (c5CloseNat_iff (Fin.ofNat 5 p.2) (Fin.ofNat 5 q.2)).mpr h5
      have hcoord : ∀ i : Fin 3, (toC7pow3C5 p).1 i = (toC7pow3C5 q).1 i ∨
          C7.Adj ((toC7pow3C5 p).1 i) ((toC7pow3C5 q).1 i) := by
        intro i
        rcases h3 with heq | hadj
        · exact Or.inl (congrFun heq i)
        · exact ((strongPowPi_adj C7 3 _ _).mp hadj).2 i
      have hb0 : c7CloseNat p.1.1 q.1.1 = true := by
        rw [← ZMod.val_natCast_of_lt hp0, ← ZMod.val_natCast_of_lt hq0]
        exact (c7CloseNat_iff _ _).mpr (hcoord 0)
      have hb1 : c7CloseNat p.1.2.1 q.1.2.1 = true := by
        rw [← ZMod.val_natCast_of_lt hp1, ← ZMod.val_natCast_of_lt hq1]
        exact (c7CloseNat_iff _ _).mpr (hcoord 1)
      have hb2 : c7CloseNat p.1.2.2 q.1.2.2 = true := by
        rw [← ZMod.val_natCast_of_lt hp2, ← ZMod.val_natCast_of_lt hq2]
        exact (c7CloseNat_iff _ _).mpr (hcoord 2)
      simp [c7pow3C5SepBool, hb0, hb1, hb2, h5b] at hsep
    exact not_or.mp hc
  let L := c7pow3C5List.map toC7pow3C5
  have hL_nd : L.Nodup :=
    List.pairwise_map.mpr (hpw.imp_of_mem fun {p q} hp hq hsep => (hnotclose p hp q hq hsep).1)
  have hL_ind : (strongPowPi C7 3 ⊠ SimpleGraph.cycleGraph 5).IsIndepSet (L.toFinset : Set _) :=
    isIndepSet_of_pairwise (List.pairwise_map.mpr (hpw.imp_of_mem fun {p q} hp hq hsep =>
      (hnotclose p hp q hq hsep).2))
  have hcard : 74 ≤ (strongPowPi C7 3 ⊠ SimpleGraph.cycleGraph 5).indepNum := by
    have hlen : L.toFinset.card = 74 := by rw [List.toFinset_card_of_nodup hL_nd]; rfl
    rw [← hlen]
    exact hL_ind.card_le_indepNum
  have hiso : (strongPowPi C7 3 ⊠ SimpleGraph.cycleGraph 5) ≃g
      (strongPowPi (SimpleGraph.cycleGraph 7) 3 ⊠ SimpleGraph.cycleGraph 5) :=
    strongProdCongr (strongPowPiCongr20 c7IsoCycleGraph 3) (RelIso.refl _)
  rw [← iso_indepNum_eq hiso]
  exact hcard

/-- **Wedge C Theorem C2.1 (`S2a` Quadratic Port-Gain Identity — `Zero sorry`):**
For ANY zero-double-hit `H₆` `Realisation` with `B + b = M`, `H = V = b`, and `N + A + D = M`,
the `S2a` substituted size `B' + H'` equals `M² + b²` identically (`baseR5` `b = 8 → 134,753`;
`orb0_b5` `b = 5 → 134,714`). -/
theorem thmC2_1_quadratic_port_gain (M b B N A D : ℕ)
    (hB : B + b = M) (hX : N + A + D = M) :
    (B * B + b * D + b * A + D * b + A * b) + (b * N + N * b) = M * M + b * b := by
  have h1 : B * B + 2 * b * (N + A + D) = B * B + 2 * b * M := by rw [hX]
  have h2 : M = B + b := hB.symm
  rw [h2] at h1 ⊢
  linarith

/-! ## Section 3: Wedge A (`S20-UB1` Closure) — `Lemma A1` & Face-Mass `Lemma A3` (`Zero sorry`) -/

private theorem psd_zero_quad_mulVec_eq_zero {V : Type*} [Fintype V] [DecidableEq V]
    {Q : Matrix V V ℝ} (hQ : Q.PosSemidef) (hQsym : Q.IsSymm)
    (x : V → ℝ) (hx : star x ⬝ᵥ Q.mulVec x = 0) :
    Q.mulVec x = 0 := by
  funext i
  by_contra hne
  let y : V → ℝ := Pi.single i 1
  have hyQx : y ⬝ᵥ Q.mulVec x = (Q.mulVec x) i := by simp [y, dotProduct, Pi.single_apply]
  have hxQy : x ⬝ᵥ Q.mulVec y = y ⬝ᵥ Q.mulVec x := by
    simp only [dotProduct, Matrix.mulVec, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => ?_
    rw [hQsym.apply j k]; ring
  have hyQy_nn : 0 ≤ y ⬝ᵥ Q.mulVec y := by
    simpa [star_trivial] using hQ.dotProduct_mulVec_nonneg y
  set a : ℝ := (Q.mulVec x) i
  set b : ℝ := y ⬝ᵥ Q.mulVec y
  let t : ℝ := -a / (b + 1)
  have hge : 0 ≤ star (x + t • y) ⬝ᵥ Q.mulVec (x + t • y) :=
    hQ.dotProduct_mulVec_nonneg (x + t • y)
  have hexp : star (x + t • y) ⬝ᵥ Q.mulVec (x + t • y) =
      (star x ⬝ᵥ Q.mulVec x) + 2 * t * a + t ^ 2 * b := by
    simp only [star_trivial, Matrix.mulVec_add, Matrix.mulVec_smul,
      dotProduct_add, add_dotProduct, dotProduct_smul, smul_dotProduct, smul_eq_mul]
    have hx' : x ⬝ᵥ Q.mulVec x = star x ⬝ᵥ Q.mulVec x := rfl
    rw [hx', hxQy, hyQx]; ring
  rw [hexp, hx, zero_add] at hge
  have hb1 : 0 < b + 1 := by linarith
  have hneg : 2 * t * a + t ^ 2 * b < 0 := by
    have hcalc : 2 * t * a + t ^ 2 * b = -(a ^ 2 * (b + 2)) / (b + 1) ^ 2 := by
      dsimp [t]; field_simp [hb1.ne']; ring
    rw [hcalc, neg_div]
    exact neg_lt_zero.mpr (div_pos (mul_pos (sq_pos_of_ne_zero hne) (by linarith)) (sq_pos_of_pos hb1))
  linarith

private theorem c7LovaszCert_W_diag (i : Fin 7) : c7LovaszCert.W i i = 1 := by
  simp [c7LovaszCert, oddCycleLovaszCert, LovaszCert.withBeta]

private theorem c7LovaszCert_W_nonneg (i j : Fin 7) : 0 ≤ c7LovaszCert.W i j := by
  simp only [c7LovaszCert, oddCycleLovaszCert, LovaszCert.withBeta, Matrix.of_apply]
  split_ifs
  · norm_num
  · have hpi7 : Real.pi / (7 : ℝ) < Real.pi / 2 := by
      have := Real.pi_pos; linarith
    have hpi7_gt : -(Real.pi / 2) < Real.pi / (7 : ℝ) := by
      have := Real.pi_pos; linarith
    have hc : 0 < Real.cos (Real.pi / ((2 * 3 + 1 : ℕ) : ℝ)) := by
      rw [show ((2 * 3 + 1 : ℕ) : ℝ) = 7 by norm_num]
      exact Real.cos_pos_of_mem_Ioo ⟨hpi7_gt, hpi7⟩
    exact inv_nonneg.mpr (mul_nonneg (by norm_num) hc.le)
  · norm_num

private theorem c7LovaszCert_pow_W_diag : ∀ (d : ℕ) (x : StrongPowV (Fin 7) d),
    (c7LovaszCert.pow d).W x x = 1
  | 0, PUnit.unit => by
    change LovaszCert.unit.{0}.W PUnit.unit PUnit.unit = 1
    rfl
  | d + 1, (a, rx) => by
    change (c7LovaszCert.W ⊗ₖ (c7LovaszCert.pow d).W) (a, rx) (a, rx) = 1
    rw [Matrix.kronecker_apply, c7LovaszCert_W_diag a, c7LovaszCert_pow_W_diag d rx, mul_one]

private theorem c7LovaszCert_pow_W_nonneg : ∀ (d : ℕ) (x y : StrongPowV (Fin 7) d),
    0 ≤ (c7LovaszCert.pow d).W x y
  | 0, PUnit.unit, PUnit.unit => by
    change (0 : ℝ) ≤ LovaszCert.unit.{0}.W PUnit.unit PUnit.unit
    simp [LovaszCert.unit]
  | d + 1, (a, rx), (b, ry) => by
    change 0 ≤ (c7LovaszCert.W ⊗ₖ (c7LovaszCert.pow d).W) (a, rx) (b, ry)
    rw [Matrix.kronecker_apply]
    exact mul_nonneg (c7LovaszCert_W_nonneg a b) (c7LovaszCert_pow_W_nonneg d rx ry)

/-- **Wedge A Lemma A1a (`Zero sorry`):** For every `d > 0`, `lovaszThetaC7 ^ d` is NEVER a
natural number (proved in 10 lines via `NonPerronBarrier.lean`'s Galois conjugate `β < -11`). -/
theorem thmA1_lovaszThetaC7_pow_not_nat (d : ℕ) (hd : 0 < d) (m : ℕ) :
    (m : ℝ) ≠ lovaszThetaC7 ^ d := by
  intro heq
  obtain ⟨β, hβ_root, hβ_lt⟩ := exists_lovaszCubic_root_lt_neg_eleven
  let p : Polynomial ℤ := Polynomial.X - Polynomial.C (m : ℤ)
  have hp_root : p.eval₂ (Int.castRingHom ℝ) (lovaszThetaC7 ^ d) = 0 := by
    simp [p, heq]
  have hβ_eq : p.eval₂ (Int.castRingHom ℝ) (β ^ d) = 0 :=
    lovaszCubic_eval₂_int_conj p d hd hp_root hβ_root
  simp only [p, Polynomial.eval₂_sub, Polynomial.eval₂_X, Polynomial.eval₂_C,
    Int.coe_castRingHom, Int.cast_natCast, sub_eq_zero] at hβ_eq
  have hθ_pos : 0 < lovaszThetaC7 := inv_pos.mp c7LovaszCert.hβ
  have hθ_lt : lovaszThetaC7 < 4 := by
    unfold lovaszThetaC7
    have hcos_pos : 0 < Real.cos (Real.pi / 7) :=
      Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
    have hcos_le : Real.cos (Real.pi / 7) ≤ 1 := Real.cos_le_one _
    rw [div_lt_iff₀ (by linarith)]
    linarith
  have hβ_abs : lovaszThetaC7 < |β| := by
    rw [abs_of_neg (by linarith)]
    linarith
  have hpow_lt : lovaszThetaC7 ^ d < |β| ^ d := pow_lt_pow_left₀ hβ_abs hθ_pos.le hd.ne'
  rw [← abs_pow, hβ_eq, abs_of_nonneg (Nat.cast_nonneg m), heq] at hpow_lt
  exact lt_irrefl _ hpow_lt

/-- **Wedge A Lemma A1b (`Zero sorry`):** For every `d > 0` and every nonempty independent set `I`
of `C₇^d`, the uniform indicator `p = 1_I / |I|` NEVER lies on the Lovász min-face `P_+(C₇^d)`
(its quadratic energy `pᵀ W_d p = 1 / |I|` is strictly greater than `lovaszThetaC7⁻¹ ^ d`). -/
theorem thmA1_no_indepSet_on_minface (d : ℕ) (hd : 0 < d)
    (I : Finset (StrongPowV (Fin 7) d)) (hIne : I.Nonempty)
    (hI : (strongPow (SimpleGraph.cycleGraph 7) d).IsIndepSet (I : Set _)) :
    let p : StrongPowV (Fin 7) d → ℝ := fun x => if x ∈ I then (I.card : ℝ)⁻¹ else 0
    lovaszThetaC7⁻¹ ^ d < star p ⬝ᵥ (c7LovaszCert.pow d).W.mulVec p := by
  intro p
  have hcard_pos : (0 : ℝ) < (I.card : ℝ) := Nat.cast_pos.mpr (Finset.card_pos.mpr hIne)
  have hquad : star p ⬝ᵥ (c7LovaszCert.pow d).W.mulVec p = (I.card : ℝ)⁻¹ := by
    have h1 : star p ⬝ᵥ (c7LovaszCert.pow d).W.mulVec p =
        ∑ x ∈ I, ∑ y ∈ I, (I.card : ℝ)⁻¹ * ((c7LovaszCert.pow d).W x y * (I.card : ℝ)⁻¹) := by
      simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, p,
        ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_mem, Finset.univ_inter]
      refine Finset.sum_congr rfl fun x _ => Finset.mul_sum _ _ _
    rw [h1]
    have hdiag : ∀ x ∈ I, ∑ y ∈ I, (I.card : ℝ)⁻¹ * ((c7LovaszCert.pow d).W x y * (I.card : ℝ)⁻¹) =
        (I.card : ℝ)⁻¹ * (I.card : ℝ)⁻¹ := by
      intro x hx
      rw [Finset.sum_eq_single x]
      · rw [c7LovaszCert_pow_W_diag d x, one_mul]
      · intro y hy hne
        rw [(c7LovaszCert.pow d).nonadj_zero x y hne.symm (hI hx hy hne.symm), zero_mul, mul_zero]
      · intro hx'; exact absurd hx hx'
    rw [Finset.sum_congr rfl hdiag, Finset.sum_const, nsmul_eq_mul]
    field_simp [hcard_pos.ne']
  rw [hquad]
  have hle : (I.card : ℝ) ≤ lovaszThetaC7 ^ d := by
    have h := (c7LovaszCert.pow d).card_le hI
    simpa [inv_pow, inv_inv] using h
  have hlt : (I.card : ℝ) < lovaszThetaC7 ^ d :=
    lt_of_le_of_ne hle (thmA1_lovaszThetaC7_pow_not_nat d hd I.card)
  rw [inv_pow]
  exact (inv_lt_inv₀ (pow_pos (inv_pos.mp c7LovaszCert.hβ) d) hcard_pos).mpr hlt

/-- **Wedge A Lemma A3 (Face-Mass Lemma & Direction-Inversion — `Zero sorry`):**
For EVERY `d : ℕ` and EVERY min-face probability distribution `p ∈ P_+(C₇^d)`
(`p ≥ 0`, `∑ p = 1`, `pᵀ W_d p = ϑ⁻ᵈ`):
1. Pointwise cap: `∀ x, p x ≤ ϑ⁻ᵈ`;
2. Subset mass cap: `∀ S, ∑ x ∈ S, p x ≤ |S| · ϑ⁻ᵈ`;
3. Support size lower bound: `ϑᵈ ≤ |supp(p)|`;
4. TV & KL direction inversion: `1 - |S| ϑ⁻ᵈ ≤ 1 - p(S)` and (for `p(S) > 0`)
   `log(ϑᵈ / |S|) ≤ -log(p(S))`! -/
theorem thmA3_face_mass_lemma (d : ℕ)
    (p : StrongPowV (Fin 7) d → ℝ)
    (hp_nn : ∀ x, 0 ≤ p x) (hp_sum : (∑ x, p x) = 1)
    (hmin : star p ⬝ᵥ (c7LovaszCert.pow d).W.mulVec p = lovaszThetaC7⁻¹ ^ d) :
    (∀ x, p x ≤ lovaszThetaC7⁻¹ ^ d) ∧
    (∀ S : Finset (StrongPowV (Fin 7) d), (∑ x ∈ S, p x) ≤ (S.card : ℝ) * lovaszThetaC7⁻¹ ^ d) ∧
    (lovaszThetaC7 ^ d ≤ ((Finset.univ.filter fun x => 0 < p x).card : ℝ)) ∧
    (∀ S : Finset (StrongPowV (Fin 7) d),
      1 - (S.card : ℝ) * lovaszThetaC7⁻¹ ^ d ≤ 1 - ∑ x ∈ S, p x) ∧
    (∀ S : Finset (StrongPowV (Fin 7) d), 0 < (∑ x ∈ S, p x) →
      Real.log (lovaszThetaC7 ^ d / (S.card : ℝ)) ≤ -Real.log (∑ x ∈ S, p x)) := by
  let cert := c7LovaszCert.pow d
  let Q := cert.W - (lovaszThetaC7⁻¹ ^ d) • Matrix.of (fun _ _ : StrongPowV (Fin 7) d => (1 : ℝ))
  have hQsym : Q.IsSymm := by
    apply Matrix.IsSymm.ext; intro i j
    simp only [Q, Matrix.sub_apply, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul, mul_one]
    rw [cert.symm.apply]
  have hJp : (Matrix.of (fun _ _ : StrongPowV (Fin 7) d => (1 : ℝ))).mulVec p = fun _ => (1 : ℝ) := by
    funext x; simp [Matrix.mulVec, dotProduct, hp_sum]
  have hQp_quad : star p ⬝ᵥ Q.mulVec p = 0 := by
    simp only [Q, Matrix.sub_mulVec, Matrix.smul_mulVec, hJp, dotProduct_sub, dotProduct_smul,
      smul_eq_mul]
    have h1 : star p ⬝ᵥ (fun _ => (1 : ℝ)) = 1 := by simp [dotProduct, hp_sum]
    rw [h1, mul_one]; exact sub_eq_zero.mpr hmin
  have hQp0 : Q.mulVec p = 0 := psd_zero_quad_mulVec_eq_zero cert.psd hQsym p hQp_quad
  have hWp : ∀ x, (cert.W.mulVec p) x = lovaszThetaC7⁻¹ ^ d := by
    intro x
    have hx := congrFun hQp0 x
    simp only [Q, Matrix.sub_mulVec, Matrix.smul_mulVec, hJp, Pi.sub_apply, Pi.smul_apply,
      smul_eq_mul, mul_one, Pi.zero_apply] at hx
    linarith
  have hpt : ∀ x, p x ≤ lovaszThetaC7⁻¹ ^ d := by
    intro x
    rw [← hWp x]
    change p x ≤ ∑ y : StrongPowV (Fin 7) d, cert.W x y * p y
    have hterm : p x = cert.W x x * p x := by rw [c7LovaszCert_pow_W_diag d x, one_mul]
    rw [hterm]
    exact Finset.single_le_sum (fun y _ => mul_nonneg (c7LovaszCert_pow_W_nonneg d x y) (hp_nn y))
      (Finset.mem_univ x)
  have hsub : ∀ S : Finset (StrongPowV (Fin 7) d),
      (∑ x ∈ S, p x) ≤ (S.card : ℝ) * lovaszThetaC7⁻¹ ^ d := fun S => by
    calc ∑ x ∈ S, p x
        ≤ ∑ _x ∈ S, lovaszThetaC7⁻¹ ^ d := Finset.sum_le_sum fun x _ => hpt x
      _ = (S.card : ℝ) * lovaszThetaC7⁻¹ ^ d := by simp
  have hsupp : lovaszThetaC7 ^ d ≤ ((Finset.univ.filter fun x => 0 < p x).card : ℝ) := by
    let supp := Finset.univ.filter fun x => 0 < p x
    have hsum_supp : (∑ x ∈ supp, p x) = 1 := by
      rw [← hp_sum]
      refine Finset.sum_subset (Finset.subset_univ supp) fun x _ hx => ?_
      simp only [supp, Finset.mem_filter, Finset.mem_univ, true_and, not_lt] at hx
      exact le_antisymm hx (hp_nn x)
    have h1 := hsub supp
    rw [hsum_supp, inv_pow] at h1
    have hθ_pos : 0 < lovaszThetaC7 ^ d := pow_pos (inv_pos.mp c7LovaszCert.hβ) d
    have hmul : 1 * lovaszThetaC7 ^ d ≤ ((supp.card : ℝ) * (lovaszThetaC7 ^ d)⁻¹) * lovaszThetaC7 ^ d :=
      mul_le_mul_of_nonneg_right h1 hθ_pos.le
    rwa [one_mul, mul_assoc, inv_mul_cancel₀ hθ_pos.ne', mul_one] at hmul
  have htv : ∀ S, 1 - (S.card : ℝ) * lovaszThetaC7⁻¹ ^ d ≤ 1 - ∑ x ∈ S, p x := fun S => by
    linarith [hsub S]
  have hkl : ∀ S : Finset (StrongPowV (Fin 7) d), 0 < (∑ x ∈ S, p x) →
      Real.log (lovaszThetaC7 ^ d / (S.card : ℝ)) ≤ -Real.log (∑ x ∈ S, p x) := by
    intro S hpS
    have hScard_pos : (0 : ℝ) < (S.card : ℝ) := by
      by_contra h0
      have hSc : S.card = 0 := by
        have hle0 : (S.card : ℝ) ≤ 0 := not_lt.mp h0
        have : S.card ≤ 0 := by exact_mod_cast hle0
        omega
      rw [Finset.card_eq_zero.mp hSc, Finset.sum_empty] at hpS
      exact lt_irrefl 0 hpS
    have hθ_pos : 0 < lovaszThetaC7 ^ d := pow_pos (inv_pos.mp c7LovaszCert.hβ) d
    have hle_div : ∑ x ∈ S, p x ≤ (S.card : ℝ) / lovaszThetaC7 ^ d := by
      simpa [div_eq_mul_inv, inv_pow] using hsub S
    have hlog := Real.log_le_log hpS hle_div
    rw [Real.log_div hScard_pos.ne' hθ_pos.ne'] at hlog
    rw [Real.log_div hθ_pos.ne' hScard_pos.ne']
    linarith
  exact ⟨hpt, hsub, hsupp, htv, hkl⟩

/-! ## Section 4: Wedge B (`S20-UB2` + `S20-DIAG-2`) — `Thm B2.1` (`m = 3`) & `Lemma B3.2` (`Zero sorry`) -/

/-- An `m`-tensor `T : (Fin m → V) → F` is `indep_zero` on `G` if `T(u,...,u) ≠ 0` for all `u`
and `T(v) = 0` whenever `Set.range v` is an independent set of `G` with at least 2 vertices. -/
structure IsIndepZeroTensor {V F : Type*} [Zero F] (G : SimpleGraph V) (m : ℕ)
    (T : (Fin m → V) → F) : Prop where
  diag_ne_zero : ∀ u : V, T (fun _ => u) ≠ 0
  indep_zero : ∀ v : Fin m → V, G.IsIndepSet (Set.range v) →
    (∃ i j : Fin m, v i ≠ v j) → T v = 0

/-- 3rd Kronecker power of a 3-tensor `T` on `V` evaluated on `Fin 3 → (Fin 3 → V)`. -/
def tensorCube3 {V F : Type*} [CommSemiring F] (T : (Fin 3 → V) → F) :
    (Fin 3 → (Fin 3 → V)) → F :=
  fun v => ∏ c : Fin 3, T (fun i => v i c)

/-- **Wedge B Theorem B2.1a (3-Witness `⊗`-Stability Dichotomy — `Zero sorry`):**
If `T` is `indep_zero` on `G` and its 3rd Kronecker power `T^{⊗3}` is `indep_zero` on `G^{⊠3}`,
then SOME pair of distinct coordinates `i ≠ j : Fin 3` is NEVER separated on `supp(T)`! -/
theorem thmB2_1_indepZero3_dichotomy {V F : Type*} [CommRing F] [IsDomain F]
    {G : SimpleGraph V} {T : (Fin 3 → V) → F}
    (hT3 : IsIndepZeroTensor (strongPowPi G 3) 3 (tensorCube3 T)) :
    ∃ i j : Fin 3, i ≠ j ∧
      ∀ t : Fin 3 → V, t i ≠ t j → ¬ G.Adj (t i) (t j) → T t = 0 := by
  by_contra hall
  push Not at hall
  obtain ⟨t01, h01_ne, h01_na, h01_nz⟩ := hall 0 1 (by decide)
  obtain ⟨t02, h02_ne, h02_na, h02_nz⟩ := hall 0 2 (by decide)
  obtain ⟨t12, h12_ne, h12_na, h12_nz⟩ := hall 1 2 (by decide)
  let v : Fin 3 → (Fin 3 → V) := fun i c =>
    match c with
    | ⟨0, _⟩ => t01 i
    | ⟨1, _⟩ => t02 i
    | ⟨2, _⟩ => t12 i
  have hv_sep : ∀ i j : Fin 3, i ≠ j → v i ≠ v j ∧ ¬ (strongPowPi G 3).Adj (v i) (v j) := by
    intro i j hij
    have hnot : ¬ (v i = v j ∨ (strongPowPi G 3).Adj (v i) (v j)) := by
      intro h
      have hallc : ∀ c : Fin 3, v i c = v j c ∨ G.Adj (v i c) (v j c) := by
        intro c
        rcases h with heq | hadj
        · exact Or.inl (congrFun heq c)
        · exact ((strongPowPi_adj G 3 _ _).mp hadj).2 c
      fin_cases i <;> fin_cases j
      · exact hij rfl
      · rcases hallc 0 with h1 | h2; exact h01_ne h1; exact h01_na h2
      · rcases hallc 1 with h1 | h2; exact h02_ne h1; exact h02_na h2
      · rcases hallc 0 with h1 | h2; exact h01_ne h1.symm; exact h01_na h2.symm
      · exact hij rfl
      · rcases hallc 2 with h1 | h2; exact h12_ne h1; exact h12_na h2
      · rcases hallc 1 with h1 | h2; exact h02_ne h1.symm; exact h02_na h2.symm
      · rcases hallc 2 with h1 | h2; exact h12_ne h1.symm; exact h12_na h2.symm
      · exact hij rfl
    exact not_or.mp hnot
  have hv_ind : (strongPowPi G 3).IsIndepSet (Set.range v) := by
    rintro _ ⟨i, rfl⟩ _ ⟨j, rfl⟩ hne
    exact (hv_sep i j (fun h => hne (congrArg v h))).2
  have hzero : tensorCube3 T v = 0 :=
    hT3.indep_zero v hv_ind ⟨0, 1, (hv_sep 0 1 (by decide)).1⟩
  have hnz : tensorCube3 T v ≠ 0 := by
    unfold tensorCube3
    rw [Fin.prod_univ_three]
    exact mul_ne_zero (mul_ne_zero h01_nz h02_nz) h12_nz
  exact hnz hzero

private lemma exists_notMem_finset_submodules20 {F M ι : Type*} [Field F] [Infinite F]
    [AddCommGroup M] [Module F M] (s : Finset ι) (H : ι → Submodule F M)
    (hproper : ∀ i ∈ s, H i ≠ ⊤) :
    ∃ x : M, ∀ i ∈ s, x ∉ H i := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨0, fun _ hi => (Finset.notMem_empty _ hi).elim⟩
  | @insert a s ha ih =>
      obtain ⟨x, hx⟩ := ih fun i hi => hproper i (Finset.mem_insert_of_mem hi)
      by_cases hxa : x ∉ H a
      · exact ⟨x, fun i hi => (Finset.mem_insert.mp hi).elim (fun h => h ▸ hxa) (hx i)⟩
      · push Not at hxa
        have hex_y : ∃ y : M, y ∉ H a := by
          by_contra hall; push Not at hall
          exact hproper a (Finset.mem_insert_self a s) (eq_top_iff.mpr fun z _ => hall z)
        obtain ⟨y, hy⟩ := hex_y
        have huniq : ∀ j ∈ s, ∃ c₀ : F, ∀ c : F, x + c • y ∈ H j → c = c₀ := by
          intro j hj
          by_cases hex : ∃ c₀ : F, x + c₀ • y ∈ H j
          · obtain ⟨c₀, hc₀⟩ := hex
            refine ⟨c₀, fun c hc => ?_⟩
            by_contra hne
            have hdiff : (c - c₀) • y ∈ H j := by
              rw [show (c - c₀) • y = (x + c • y) - (x + c₀ • y) by rw [sub_smul]; abel]
              exact (H j).sub_mem hc hc₀
            have hyj : y ∈ H j := by
              rw [show y = (c - c₀)⁻¹ • ((c - c₀) • y) by
                rw [smul_smul, inv_mul_cancel₀ (sub_ne_zero.mpr hne), one_smul]]
              exact (H j).smul_mem _ hdiff
            have hxj : x ∈ H j := by
              rw [show x = (x + c₀ • y) - c₀ • y by abel]
              exact (H j).sub_mem hc₀ ((H j).smul_mem _ hyj)
            exact hx j hj hxj
          · exact ⟨0, fun c hc => absurd ⟨c, hc⟩ hex⟩
        choose cBad hcBad using fun j (hj : j ∈ s) => huniq j hj
        let badSet : Finset F := insert 0 (s.attach.image fun j => cBad j.1 j.2)
        obtain ⟨c, hc⟩ := Infinite.exists_notMem_finset badSet
        have hc0 : c ≠ 0 := fun h0 => hc (by rw [h0]; exact Finset.mem_insert_self 0 _)
        refine ⟨x + c • y, fun i hi => ?_⟩
        rcases Finset.mem_insert.mp hi with rfl | his
        · intro hmem
          have hcy : c • y ∈ H i := by
            rw [show c • y = (x + c • y) - x by abel]
            exact (H i).sub_mem hmem hxa
          exact hy (by
            rw [show y = c⁻¹ • (c • y) by rw [smul_smul, inv_mul_cancel₀ hc0, one_smul]]
            exact (H i).smul_mem _ hcy)
        · intro hmem
          exact hc (Finset.mem_insert_of_mem (Finset.mem_image.mpr
            ⟨⟨i, his⟩, Finset.mem_attach _ _, (hcBad i his c hmem).symm⟩))

private lemma rank_block_diag_le20 {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    (U : Finset V)
    (M₁ : Matrix {v : V // v ∈ U} {v : V // v ∈ U} F)
    (M₂ : Matrix {v : V // v ∉ U} {v : V // v ∉ U} F)
    (M : Matrix V V F)
    (hM : ∀ i j : V, M i j =
      if hi : i ∈ U then (if hj : j ∈ U then M₁ ⟨i, hi⟩ ⟨j, hj⟩ else 0)
      else (if hj : j ∈ U then 0 else M₂ ⟨i, hi⟩ ⟨j, hj⟩)) :
    M.rank ≤ M₁.rank + M₂.rank := by
  classical
  obtain ⟨L₁, R₁, hLR₁⟩ := exists_mul_eq_of_rank M₁
  obtain ⟨L₂, R₂, hLR₂⟩ := exists_mul_eq_of_rank M₂
  let L : Matrix V (Fin M₁.rank ⊕ Fin M₂.rank) F := Matrix.of fun i k =>
    match k with
    | Sum.inl k₁ => if hi : i ∈ U then L₁ ⟨i, hi⟩ k₁ else 0
    | Sum.inr k₂ => if hi : i ∈ U then 0 else L₂ ⟨i, hi⟩ k₂
  let R : Matrix (Fin M₁.rank ⊕ Fin M₂.rank) V F := Matrix.of fun k j =>
    match k with
    | Sum.inl k₁ => if hj : j ∈ U then R₁ k₁ ⟨j, hj⟩ else 0
    | Sum.inr k₂ => if hj : j ∈ U then 0 else R₂ k₂ ⟨j, hj⟩
  have hLR : L * R = M := by
    ext i j
    rw [Matrix.mul_apply, Fintype.sum_sum_type, hM i j]
    by_cases hi : i ∈ U <;> by_cases hj : j ∈ U
    · simp only [hi, hj, ↓reduceDIte]
      have hentry : M₁ ⟨i, hi⟩ ⟨j, hj⟩ = (L₁ * R₁) ⟨i, hi⟩ ⟨j, hj⟩ := by rw [hLR₁]
      rw [hentry, Matrix.mul_apply]; dsimp only [L, R]; simp [hi, hj]
    · dsimp only [L, R]; simp [hi, hj]
    · dsimp only [L, R]; simp [hi, hj]
    · simp only [hi, hj, ↓reduceDIte]
      have hentry : M₂ ⟨i, hi⟩ ⟨j, hj⟩ = (L₂ * R₂) ⟨i, hi⟩ ⟨j, hj⟩ := by rw [hLR₂]
      rw [hentry, Matrix.mul_apply]; dsimp only [L, R]; simp [hi, hj]
  calc M.rank = (L * R).rank := by rw [hLR]
    _ ≤ L.rank := Matrix.rank_mul_le_left L R
    _ ≤ Fintype.card (Fin M₁.rank ⊕ Fin M₂.rank) := Matrix.rank_le_card_width L
    _ = M₁.rank + M₂.rank := by simp

private theorem fin3_exhaust (a b c q : Fin 3) (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c) :
    q = a ∨ q = b ∨ q = c := by
  revert a b c q; decide

private lemma pairClique3_sliceRank_ge_minrank_infinite {V F : Type*}
    [Fintype V] [DecidableEq V] [Field F] [Infinite F]
    {G : SimpleGraph V} {T : (Fin 3 → V) → F}
    (hT : IsIndepZeroTensor G 3 T)
    {i₀ j₀ : Fin 3} (hij : i₀ ≠ j₀)
    (hpair : ∀ t : Fin 3 → V, t i₀ ≠ t j₀ → ¬ G.Adj (t i₀) (t j₀) → T t = 0)
    {k : ℕ} (hk : HasSliceRankLe 3 T k) :
    ∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank ≤ k := by
  classical
  -- Find the unique third coordinate `c₀ ∉ {i₀, j₀}`
  let c₀ : Fin 3 :=
    if h0 : (0 : Fin 3) ≠ i₀ ∧ (0 : Fin 3) ≠ j₀ then 0
    else if h1 : (1 : Fin 3) ≠ i₀ ∧ (1 : Fin 3) ≠ j₀ then 1 else 2
  have hc₀_ne : c₀ ≠ i₀ ∧ c₀ ≠ j₀ := by
    dsimp [c₀]; fin_cases i₀ <;> fin_cases j₀ <;> simp_all
  -- Helper: build `t : Fin 3 → V` placing `x` at `c₀`, `y` at `i₀`, `z` at `j₀`
  let mkT : V → V → V → (Fin 3 → V) := fun x y z p =>
    if p = c₀ then x else if p = i₀ then y else z
  have hmk_c₀ : ∀ x y z, mkT x y z c₀ = x := fun _ _ _ => by simp [mkT]
  have hmk_i₀ : ∀ x y z, mkT x y z i₀ = y := fun _ _ _ => by
    simp [mkT, hc₀_ne.1.symm]
  have hmk_j₀ : ∀ x y z, mkT x y z j₀ = z := fun _ _ _ => by
    simp [mkT, hc₀_ne.2.symm, hij.symm]
  have hmk_diag : ∀ u, mkT u u u = fun _ => u := fun u => by
    funext p; dsimp [mkT]; split_ifs <;> rfl
  rcases hk with ⟨P, hP, hsum⟩
  choose idx a B hB hmul using hP
  let S_c : Finset (Fin k) := Finset.univ.filter fun r => idx r = c₀
  let S_rest : Finset (Fin k) := Finset.univ.filter fun r => idx r ≠ c₀
  -- Orthogonal complement `W = {w : V → F | ∀ r ∈ S_c, ∑ x, w x * a r x = 0}`
  let linA : Fin k → (V → F) →ₗ[F] F := fun r =>
    { toFun := fun w : V → F => ∑ x : V, w x * a r x
      map_add' := fun w₁ w₂ => by simp [add_mul, Finset.sum_add_distrib]
      map_smul' := fun c w => by simp [mul_assoc, ← Finset.mul_sum] }
  let W : Submodule F (V → F) := ⨅ r ∈ S_c, LinearMap.ker (linA r)
  -- Define `Y_bad := {y : V | ∀ w ∈ W, ∑ x, w x * T (mkT x y y) = 0}`
  let Y_bad : Finset V := Finset.univ.filter fun y =>
    ∀ w : W, ∑ x : V, w.1 x * T (mkT x y y) = 0
  -- Part 1: On `V \ Y_bad`, hyperplane avoidance in `W` yields a Haemers matrix of rank ≤ |S_rest|
  let linY : V → W →ₗ[F] F := fun y =>
    { toFun := fun w : W => ∑ x : V, w.1 x * T (mkT x y y)
      map_add' := fun w₁ w₂ => by simp [add_mul, Finset.sum_add_distrib]
      map_smul' := fun c w => by simp [mul_assoc, ← Finset.mul_sum] }
  let H_y : V → Submodule F W := fun y => LinearMap.ker (linY y)
  have hproper : ∀ y ∈ Finset.univ.filter (fun v => v ∉ Y_bad), H_y y ≠ ⊤ := by
    intro y hy htop
    have hy' : y ∉ Y_bad := (Finset.mem_filter.mp hy).2
    apply hy'
    simp only [Y_bad, Finset.mem_filter, Finset.mem_univ, true_and]
    intro w
    have hw : w ∈ H_y y := htop ▸ Submodule.mem_top
    exact hw
  obtain ⟨w, hw⟩ := exists_notMem_finset_submodules20
    (Finset.univ.filter fun v => v ∉ Y_bad) H_y hproper
  have hw_kill : ∀ r ∈ S_c, ∑ x : V, w.1 x * a r x = 0 := fun r hr => by
    have hmem : w.1 ∈ ⨅ _ : r ∈ S_c, LinearMap.ker (linA r) := (Submodule.mem_iInf _).mp w.2 r
    exact (Submodule.mem_iInf _).mp hmem hr
  let M₂ : Matrix {v : V // v ∉ Y_bad} {v : V // v ∉ Y_bad} F :=
    Matrix.of fun y z => ∑ x : V, w.1 x * T (mkT x y.1 z.1)
  have hM₂_fit : IsFittingMatrix (G.induce {v : V | v ∉ Y_bad}) M₂ := by
    refine ⟨fun y => ?_, fun y z hyz hna => ?_⟩
    · have hy_mem : y.1 ∈ Finset.univ.filter fun v => v ∉ Y_bad :=
        Finset.mem_filter.mpr ⟨Finset.mem_univ _, y.2⟩
      exact hw y.1 hy_mem
    · change ∑ x : V, w.1 x * T (mkT x y.1 z.1) = 0
      refine Finset.sum_eq_zero fun x _ => ?_
      have ht0 : T (mkT x y.1 z.1) = 0 := by
        apply hpair (mkT x y.1 z.1)
        · rw [hmk_i₀, hmk_j₀]; exact fun h => hyz (Subtype.ext h)
        · rw [hmk_i₀, hmk_j₀]; exact hna
      rw [ht0, mul_zero]
  have hM₂_rank : M₂.rank ≤ S_rest.card := by
    -- Express `M₂` as a sum of `|S_rest|` rank-1 matrices via `L * R`
    let L₂ : Matrix {v : V // v ∉ Y_bad} {r : Fin k // r ∈ S_rest} F :=
      Matrix.of fun y r =>
        if idx r.1 = i₀ then a r.1 y.1
        else ∑ x : V, w.1 x * B r.1 (mkT x y.1 y.1)
    let R₂ : Matrix {r : Fin k // r ∈ S_rest} {v : V // v ∉ Y_bad} F :=
      Matrix.of fun r z =>
        if idx r.1 = i₀ then ∑ x : V, w.1 x * B r.1 (mkT x z.1 z.1)
        else a r.1 z.1
    have hLR₂ : L₂ * R₂ = M₂ := by
      ext y z
      simp only [Matrix.mul_apply, L₂, R₂, Matrix.of_apply, M₂, hsum, Finset.mul_sum]
      rw [Finset.sum_comm]
      have hsplit : (∑ r : Fin k, ∑ x : V, w.1 x * P r (mkT x y.1 z.1)) =
          (∑ r ∈ S_c, ∑ x : V, w.1 x * P r (mkT x y.1 z.1)) +
          (∑ r ∈ S_rest, ∑ x : V, w.1 x * P r (mkT x y.1 z.1)) := by
        rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun r => idx r = c₀)]
      rw [hsplit]
      have hzero_c : (∑ r ∈ S_c, ∑ x : V, w.1 x * P r (mkT x y.1 z.1)) = 0 := by
        refine Finset.sum_eq_zero fun r hr => ?_
        have hidx : idx r = c₀ := (Finset.mem_filter.mp hr).2
        have hB_indep : ∀ x : V, B r (mkT x y.1 z.1) = B r (mkT y.1 y.1 z.1) := fun x => by
          apply hB r
          intro p hp
          have hpne : p ≠ c₀ := by
            rw [← hidx]; exact Finset.mem_compl.mp hp |> fun h => fun heq => h (Finset.mem_singleton.mpr heq)
          simp [mkT, hpne]
        have hfact : (∑ x : V, w.1 x * P r (mkT x y.1 z.1)) =
            (∑ x : V, w.1 x * a r x) * B r (mkT y.1 y.1 z.1) := by
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun x _ => ?_
          rw [hmul r, hidx, hmk_c₀, hB_indep x]; ring
        rw [hfact, hw_kill r hr, zero_mul]
      rw [hzero_c, zero_add, ← Finset.sum_coe_sort S_rest]
      refine Finset.sum_congr rfl fun r _ => ?_
      have hrne : idx r.1 ≠ c₀ := (Finset.mem_filter.mp r.2).2
      by_cases hi : idx r.1 = i₀
      · simp only [hi, ↓reduceIte, Finset.mul_sum]
        refine Finset.sum_congr rfl fun x _ => ?_
        have hB_eq : B r.1 (mkT x z.1 z.1) = B r.1 (mkT x y.1 z.1) := by
          apply hB r.1; intro p hp
          have hpne : p ≠ i₀ := by
            rw [← hi]; exact fun heq => (Finset.mem_compl.mp hp) (Finset.mem_singleton.mpr heq)
          dsimp [mkT]; by_cases hpc : p = c₀ <;> simp [hpc, hpne]
        rw [hmul r.1, hi, hmk_i₀, hB_eq]; ring
      · have hj : idx r.1 = j₀ :=
          ((fin3_exhaust c₀ i₀ j₀ (idx r.1) hc₀_ne.1 hc₀_ne.2 hij).resolve_left hrne).resolve_left hi
        simp only [hi, ↓reduceIte, Finset.sum_mul]
        refine Finset.sum_congr rfl fun x _ => ?_
        have hB_eq : B r.1 (mkT x y.1 y.1) = B r.1 (mkT x y.1 z.1) := by
          apply hB r.1; intro p hp
          have hpne : p ≠ j₀ := by
            rw [← hj]; exact fun heq => (Finset.mem_compl.mp hp) (Finset.mem_singleton.mpr heq)
          dsimp [mkT]
          by_cases hpc : p = c₀
          · simp [hpc]
          · by_cases hpi : p = i₀
            · simp [hpi]
            · exfalso
              exact hpne (((fin3_exhaust c₀ i₀ j₀ p hc₀_ne.1 hc₀_ne.2 hij).resolve_left hpc).resolve_left hpi)
        rw [hmul r.1, hj, hmk_j₀, hB_eq]; ring
    calc M₂.rank = (L₂ * R₂).rank := by rw [hLR₂]
      _ ≤ L₂.rank := Matrix.rank_mul_le_left _ _
      _ ≤ Fintype.card {r : Fin k // r ∈ S_rest} := Matrix.rank_le_card_width _
      _ = S_rest.card := Fintype.card_coe _
  -- Part 2: On `Y_bad`, the matrix `M₁(x, y) = T(mkT x y y)` is a Haemers matrix with columns in `span{a_r : r ∈ S_c}`!
  let M₁ : Matrix {v : V // v ∈ Y_bad} {v : V // v ∈ Y_bad} F :=
    Matrix.of fun x y => T (mkT x.1 y.1 y.1)
  have hM₁_fit : IsFittingMatrix (G.induce Y_bad) M₁ := by
    refine ⟨fun y => ?_, fun x y hxy hna => ?_⟩
    · change T (mkT y.1 y.1 y.1) ≠ 0
      rw [hmk_diag]; exact hT.diag_ne_zero y.1
    · change T (mkT x.1 y.1 y.1) = 0
      have hne : x.1 ≠ y.1 := fun h => hxy (Subtype.ext h)
      apply hT.indep_zero (mkT x.1 y.1 y.1)
      · rintro _ ⟨p, rfl⟩ _ ⟨q, rfl⟩ hpq hadj
        dsimp [mkT] at hpq hadj
        split_ifs at hpq hadj
        · exact hpq rfl
        · exact hna hadj
        · exact hna hadj
        · exact hna hadj.symm
        · exact hpq rfl
        · exact hpq rfl
        · exact hna hadj.symm
        · exact hpq rfl
        · exact hpq rfl
      · exact ⟨c₀, i₀, by rw [hmk_c₀, hmk_i₀]; exact hne⟩
  have hM₁_rank : M₁.rank ≤ S_c.card := by
    -- Every column `x ↦ T(mkT x y y)` for `y ∈ Y_bad` annihilates `W = (span {a_r : r ∈ S_c})^⊥`,
    -- hence lies in `span {a_r : r ∈ S_c}` (finite-dimensional double annihilator!).
    let φ : (V → F) →ₗ[F] ({r : Fin k // r ∈ S_c} → F) :=
      { toFun := fun w r => ∑ x : V, w x * a r.1 x
        map_add' := fun w₁ w₂ => by ext r; simp [add_mul, Finset.sum_add_distrib]
        map_smul' := fun c w => by ext r; simp [mul_assoc, Finset.mul_sum] }
    have hker : LinearMap.ker φ = W := by
      ext w
      simp only [LinearMap.mem_ker, W, Submodule.mem_iInf]
      constructor
      · intro h r hr; exact congrFun h ⟨r, hr⟩
      · intro h; ext ⟨r, hr⟩; exact h r hr
    have hcol_in : ∀ y : {v : V // v ∈ Y_bad},
        ∃ c : {r : Fin k // r ∈ S_c} → F, ∀ x : V, T (mkT x y.1 y.1) = ∑ r, c r * a r.1 x := by
      intro y
      let ψ : (V → F) →ₗ[F] F :=
        { toFun := fun w => ∑ x : V, w x * T (mkT x y.1 y.1)
          map_add' := fun w₁ w₂ => by simp [add_mul, Finset.sum_add_distrib]
          map_smul' := fun c w => by simp [mul_assoc, Finset.mul_sum] }
      have hker_le : LinearMap.ker φ ≤ LinearMap.ker ψ := by
        rw [hker]
        intro w hw
        exact (Finset.mem_filter.mp y.2).2 ⟨w, hw⟩
      -- Factor `ψ` through `φ`: `∃ g : ({r // r ∈ S_c} → F) →ₗ[F] F, g ∘ₗ φ = ψ`
      let q : (V → F) ⧸ LinearMap.ker φ →ₗ[F] F := Submodule.liftQ (LinearMap.ker φ) ψ hker_le
      let e := φ.quotKerEquivRange
      obtain ⟨proj, hproj⟩ := (LinearMap.range φ).subtype.exists_leftInverse_of_injective
        (Submodule.ker_subtype _)
      let g : ({r : Fin k // r ∈ S_c} → F) →ₗ[F] F := (q.comp e.symm.toLinearMap).comp proj
      refine ⟨fun r => g (Pi.single r 1), fun x => ?_⟩
      have hpx : g (φ (Pi.single x 1)) = ψ (Pi.single x 1) := by
        have h1 : proj (φ (Pi.single x 1)) = ⟨φ (Pi.single x 1), ⟨Pi.single x 1, rfl⟩⟩ :=
          LinearMap.congr_fun hproj ⟨φ (Pi.single x 1), ⟨Pi.single x 1, rfl⟩⟩
        change q (e.symm (proj (φ (Pi.single x 1)))) = _
        rw [h1]
        have h2 : e.symm ⟨φ (Pi.single x 1), ⟨Pi.single x 1, rfl⟩⟩ =
            Submodule.Quotient.mk (Pi.single x 1) := by
          apply e.injective; simp [e]
        rw [h2]; rfl
      have hψx : ψ (Pi.single x 1) = T (mkT x y.1 y.1) := by
        simp [ψ, Pi.single_apply]
      have hφx : φ (Pi.single x 1) = ∑ r : {r : Fin k // r ∈ S_c}, a r.1 x • Pi.single r (1 : F) := by
        ext r; simp [φ, Pi.single_apply]
      rw [← hψx, ← hpx, hφx, map_sum]
      refine Finset.sum_congr rfl fun r _ => by rw [map_smul, smul_eq_mul, mul_comm]
    choose c hc using hcol_in
    let L₁ : Matrix {v : V // v ∈ Y_bad} {r : Fin k // r ∈ S_c} F :=
      Matrix.of fun x r => a r.1 x.1
    let R₁ : Matrix {r : Fin k // r ∈ S_c} {v : V // v ∈ Y_bad} F :=
      Matrix.of fun r y => c y r
    have hLR₁ : L₁ * R₁ = M₁ := by
      ext x y
      simp only [Matrix.mul_apply, L₁, R₁, Matrix.of_apply, M₁, hc y x.1]
      refine Finset.sum_congr rfl fun r _ => mul_comm _ _
    calc M₁.rank = (L₁ * R₁).rank := by rw [hLR₁]
      _ ≤ L₁.rank := Matrix.rank_mul_le_left _ _
      _ ≤ Fintype.card {r : Fin k // r ∈ S_c} := Matrix.rank_le_card_width _
      _ = S_c.card := Fintype.card_coe _
  -- Part 3: Block-diagonal concatenation `M` fits `G` with `M.rank ≤ S_c.card + S_rest.card = k`!
  let M : Matrix V V F := Matrix.of fun x y =>
    if hx : x ∈ Y_bad then (if hy : y ∈ Y_bad then M₁ ⟨x, hx⟩ ⟨y, hy⟩ else 0)
    else (if hy : y ∈ Y_bad then 0 else M₂ ⟨x, hx⟩ ⟨y, hy⟩)
  refine ⟨M, ⟨fun x => ?_, fun x y hxy hna => ?_⟩, ?_⟩
  · by_cases hx : x ∈ Y_bad
    · simp only [M, Matrix.of_apply, hx, ↓reduceDIte]; exact hM₁_fit.diag_ne_zero ⟨x, hx⟩
    · simp only [M, Matrix.of_apply, hx, ↓reduceDIte]; exact hM₂_fit.diag_ne_zero ⟨x, hx⟩
  · by_cases hx : x ∈ Y_bad <;> by_cases hy : y ∈ Y_bad
    · simp only [M, Matrix.of_apply, hx, hy, ↓reduceDIte]
      exact hM₁_fit.nonadj_zero ⟨x, hx⟩ ⟨y, hy⟩ (fun h => hxy (congrArg Subtype.val h)) hna
    · simp only [M, Matrix.of_apply, hx, hy, ↓reduceDIte]
    · simp only [M, Matrix.of_apply, hx, hy, ↓reduceDIte]
    · simp only [M, Matrix.of_apply, hx, hy, ↓reduceDIte]
      exact hM₂_fit.nonadj_zero ⟨x, hx⟩ ⟨y, hy⟩ (fun h => hxy (congrArg Subtype.val h)) hna
  · have hblk := rank_block_diag_le20 Y_bad M₁ M₂ M fun i j => by simp [M]
    have hsum_k : S_c.card + S_rest.card = k := by
      have := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (Fin k)))
        (p := fun r => idx r = c₀)
      simpa [S_c, S_rest] using this
    omega

/-- **Wedge B Theorem B2.1b (Universal Arbitrary-Field Collapse of `⊗`-Stable `indep_zero` 3-Tensors — `Zero sorry`):**
Generalizes `HigherOrderPartitionRank.lean`'s `cliqueTensor_sliceRank_ge_minrank_algClosure` from
clique tensors to ALL `⊗`-stable `indep_zero` 3-tensors over ANY field `F` (finite or infinite,
including `𝔽₇`)! -/
theorem thmB2_1_indepZero3_sliceRank_ge_minrank_algClosure {V F : Type*}
    [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : (Fin 3 → V) → F}
    (hT : IsIndepZeroTensor G 3 T)
    (hT3 : IsIndepZeroTensor (strongPowPi G 3) 3 (tensorCube3 T))
    {k : ℕ} (hk : HasSliceRankLe 3 T k) :
    ∃ M : Matrix V V (AlgebraicClosure F), IsFittingMatrix G M ∧ M.rank ≤ k := by
  obtain ⟨i₀, j₀, hij, hpair⟩ := thmB2_1_indepZero3_dichotomy hT3
  let φ := algebraMap F (AlgebraicClosure F)
  have hφ_inj : Function.Injective φ := φ.injective
  let T' : (Fin 3 → V) → AlgebraicClosure F := fun v => φ (T v)
  have hT' : IsIndepZeroTensor G 3 T' :=
    ⟨fun u => fun h => hT.diag_ne_zero u (hφ_inj (by simpa [T'] using h)),
     fun v hv hne => by simp [T', hT.indep_zero v hv hne]⟩
  have hpair' : ∀ t : Fin 3 → V, t i₀ ≠ t j₀ → ¬ G.Adj (t i₀) (t j₀) → T' t = 0 :=
    fun t hne hna => by simp [T', hpair t hne hna]
  have hk' : HasSliceRankLe 3 T' k := by
    rcases hk with ⟨P, hP, hsum⟩
    refine ⟨fun r v => φ (P r v), fun r => ?_, fun v => by simp [T', hsum v, map_sum]⟩
    rcases hP r with ⟨i, a, B, hB, hmul⟩
    exact ⟨i, fun x => φ (a x), fun v => φ (B v),
      fun x y hxy => congrArg φ (hB x y hxy), fun v => by simp [hmul v, map_mul]⟩
  exact pairClique3_sliceRank_ge_minrank_infinite hT' hij hpair' hk'

/-- **Wedge B Lemma B3.2 (Uniform-Point Circularity for `C₇⁴` Case III — `Zero sorry`):**
If ANY subset `A ⊆ (Fin 4 → ZMod 7)` satisfies `343 * α(C₇⁴[A]) < 16 * A.card`
(i.e. `α(A)/|A| < 16/343`), then by `ℤ₇⁴` translation averaging `(strongPowPi C7 4).indepNum ≤ 111`
directly! Thus no substructure-cut LP can kill Case III without already containing the theorem. -/
theorem thmB3_2_caseIII_uniform_circularity (A : Finset (Fin 4 → ZMod 7)) (αA : ℕ)
    (hA : ∀ S : Finset (Fin 4 → ZMod 7), S ⊆ A → (strongPowPi C7 4).IsIndepSet (S : Set _) → S.card ≤ αA)
    (hstrict : 343 * αA < 16 * A.card) :
    (strongPowPi C7 4).indepNum ≤ 111 := by
  obtain ⟨I, hIind, hIcard⟩ := (strongPowPi C7 4).exists_isNIndepSet_indepNum
  rw [← hIcard]
  -- Double count pairs `(t, x)` with `t : Fin 4 → ZMod 7`, `x ∈ I`, `x + t ∈ A`
  have hdc : ∑ t : Fin 4 → ZMod 7, (I.filter fun x => x + t ∈ A).card = I.card * A.card := by
    have h1 : ∀ t : Fin 4 → ZMod 7,
        (I.filter fun x => x + t ∈ A).card = ∑ x ∈ I, if x + t ∈ A then (1 : ℕ) else 0 :=
      fun t => Finset.card_filter _ _
    simp_rw [h1]
    rw [Finset.sum_comm]
    have hinner : ∀ x ∈ I, (∑ t : Fin 4 → ZMod 7, if x + t ∈ A then (1 : ℕ) else 0) = A.card := by
      intro x _
      have heq : (∑ t : Fin 4 → ZMod 7, if x + t ∈ A then (1 : ℕ) else 0) =
          ∑ y : Fin 4 → ZMod 7, if y ∈ A then (1 : ℕ) else 0 :=
        Fintype.sum_equiv (Equiv.addLeft x) _ _ (fun _ => rfl)
      have hfilt : (Finset.univ.filter fun y : Fin 4 → ZMod 7 => y ∈ A) = A := by
        ext y; simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      rw [heq, ← Finset.card_filter, hfilt]
    rw [Finset.sum_congr rfl hinner, Finset.sum_const, smul_eq_mul]
  have hshift_le : ∀ t : Fin 4 → ZMod 7, (I.filter fun x => x + t ∈ A).card ≤ αA := by
    intro t
    let Ft := (I.filter fun x => x + t ∈ A).image (fun x => x + t)
    have hcard_eq : Ft.card = (I.filter fun x => x + t ∈ A).card :=
      Finset.card_image_of_injective _ (add_left_injective t)
    rw [← hcard_eq]
    apply hA Ft
    · intro y hy
      rcases Finset.mem_image.mp hy with ⟨x, hx, rfl⟩
      exact (Finset.mem_filter.mp hx).2
    · intro y₁ hy₁ y₂ hy₂ hne hadj
      rcases Finset.mem_image.mp (Finset.mem_coe.mp hy₁) with ⟨x₁, hx₁, rfl⟩
      rcases Finset.mem_image.mp (Finset.mem_coe.mp hy₂) with ⟨x₂, hx₂, rfl⟩
      have hxne : x₁ ≠ x₂ := fun h => hne (by rw [h])
      apply hIind (Finset.mem_filter.mp hx₁).1 (Finset.mem_filter.mp hx₂).1 hxne
      rw [strongPowPi_adj] at hadj ⊢
      refine ⟨hxne, fun j => ?_⟩
      rcases hadj.2 j with heq | ha
      · exact Or.inl (add_right_cancel heq)
      · right
        have hsub : x₁ j - x₂ j = (x₁ j + t j) - (x₂ j + t j) := by ring
        have hsub' : x₂ j - x₁ j = (x₂ j + t j) - (x₁ j + t j) := by ring
        change x₁ j - x₂ j = 1 ∨ x₂ j - x₁ j = 1
        rw [hsub, hsub']
        exact ha
  have hsum_le : I.card * A.card ≤ 2401 * αA := by
    rw [← hdc]
    calc ∑ t : Fin 4 → ZMod 7, (I.filter fun x => x + t ∈ A).card
        ≤ ∑ _t : Fin 4 → ZMod 7, αA := Finset.sum_le_sum fun t _ => hshift_le t
      _ = 2401 * αA := by
        rw [Finset.sum_const, Finset.card_univ, Fintype.card_fun, Fintype.card_fin, ZMod.card,
          smul_eq_mul]
        norm_num
  have hApos : 0 < A.card := by omega
  have hlt : I.card * A.card < 112 * A.card := by
    have : 2401 * αA = 7 * (343 * αA) := by ring
    omega
  have hlt' : I.card < 112 := Nat.lt_of_mul_lt_mul_right hlt
  omega

/-! ## Section 5: Wedge D (`S20-LB2` Pushdown-Collapse Suite) — `Thms D1.1, D1.2, D1.5, D1.6` (`Zero sorry`) -/

/-- **Wedge D Theorem D1.1 (`Zero sorry`):** The CFG `S = z(1 + 10 S² + S³)` yields the exact
`ℚ`-irreducible cubic `P(r) = 4 r³ + 100 r² - 180 r - 4027 = 0`, whose positive growth rate
`ρ₁ ∈ (6, 7)` is strictly dominated by its real Galois conjugate `β ∈ (-26, -25)` (`|β| > ρ₁`),
proving `ℕ`-algebraic CFGs escape `NonPerronBarrier.lean`. -/
noncomputable def cfgNonPerronPoly : Polynomial ℚ :=
  Polynomial.C 4 * Polynomial.X ^ 3 + Polynomial.C 100 * Polynomial.X ^ 2 -
    Polynomial.C 180 * Polynomial.X - Polynomial.C 4027

theorem thmD1_1_resultant_identity (t r : ℝ)
    (ht : 2 * t ^ 3 + 10 * t ^ 2 - 1 = 0) (hr : r = 3 * t ^ 2 + 20 * t) :
    4 * r ^ 3 + 100 * r ^ 2 - 180 * r - 4027 = 0 := by
  have hdiv :
      4 * (3 * t ^ 2 + 20 * t) ^ 3 + 100 * (3 * t ^ 2 + 20 * t) ^ 2 -
        180 * (3 * t ^ 2 + 20 * t) - 4027 =
      (2 * t ^ 3 + 10 * t ^ 2 - 1) * (54 * t ^ 3 + 810 * t ^ 2 + 3600 * t + 4027) := by ring
  rw [hr, hdiv, ht, zero_mul]

theorem thmD1_1_cfg_poly_irreducible : Irreducible cfgNonPerronPoly := by
  have hdeg : cfgNonPerronPoly.natDegree = 3 := by
    unfold cfgNonPerronPoly; compute_degree!
  refine Polynomial.irreducible_of_degree_le_three_of_not_isRoot (by rw [hdeg]; decide) fun q hq => ?_
  have heval : 4 * q ^ 3 + 100 * q ^ 2 - 180 * q - 4027 = 0 := by
    simpa [cfgNonPerronPoly, Polynomial.IsRoot] using hq
  have hden_ne : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
  rw [← q.num_div_den] at heval
  field_simp [hden_ne] at heval
  have hq' : 4 * (q.num : ℚ) ^ 3 + 100 * (q.num : ℚ) ^ 2 * (q.den : ℚ) -
      180 * (q.num : ℚ) * (q.den : ℚ) ^ 2 - 4027 * (q.den : ℚ) ^ 3 = 0 := by
    linear_combination heval
  have hz : 4 * q.num ^ 3 + 100 * q.num ^ 2 * (q.den : ℤ) -
      180 * q.num * (q.den : ℤ) ^ 2 - 4027 * (q.den : ℤ) ^ 3 = 0 := by exact_mod_cast hq'
  -- Reduce modulo 5: 4 x^3 + 0 - 0 - 2 y^3 ≡ 0 (mod 5) ⇒ 4 x^3 ≡ 2 y^3 (mod 5) ⇒ x ≡ y ≡ 0 (mod 5)?
  -- Check mod 3: 4 ≡ 1, 100 ≡ 1, 180 ≡ 0, 4027 ≡ 1 ⇒ x^3 + x^2 y - y^3 ≡ 0 (mod 3) ⇒ x = y = 0 (mod 3)!
  have hmod3 : (q.num : ZMod 3) ^ 3 + (q.num : ZMod 3) ^ 2 * (q.den : ZMod 3) -
      (q.den : ZMod 3) ^ 3 = 0 := by
    have h := congrArg (Int.cast : ℤ → ZMod 3) hz
    push_cast at h
    have h4 : (4 : ZMod 3) = 1 := by decide
    have h100 : (100 : ZMod 3) = 1 := by decide
    have h180 : (180 : ZMod 3) = 0 := by decide
    have h4027 : (4027 : ZMod 3) = 1 := by decide
    rw [h4, h100, h180, h4027] at h
    simpa using h
  have hz3 : ∀ x y : ZMod 3, x ^ 3 + x ^ 2 * y - y ^ 3 = 0 → x = 0 ∧ y = 0 := by decide
  obtain ⟨hnum0, hden0⟩ := hz3 (q.num : ZMod 3) (q.den : ZMod 3) hmod3
  have h3_num : 3 ∣ q.num.natAbs :=
    Int.ofNat_dvd_left.mp ((ZMod.intCast_zmod_eq_zero_iff_dvd q.num 3).mp hnum0)
  have h3_den : 3 ∣ q.den := (ZMod.natCast_eq_zero_iff q.den 3).mp hden0
  have h3_gcd : 3 ∣ Nat.gcd q.num.natAbs q.den := Nat.dvd_gcd h3_num h3_den
  rw [q.reduced] at h3_gcd; omega

theorem thmD1_1_cfg_nonperron_roots :
    ∃ ρ₁ β : ℝ,
      4 * ρ₁ ^ 3 + 100 * ρ₁ ^ 2 - 180 * ρ₁ - 4027 = 0 ∧ 6 < ρ₁ ∧ ρ₁ < 7 ∧
      4 * β ^ 3 + 100 * β ^ 2 - 180 * β - 4027 = 0 ∧ -26 < β ∧ β < -25 ∧
      ρ₁ < |β| := by
  let f : ℝ → ℝ := fun x => 4 * x ^ 3 + 100 * x ^ 2 - 180 * x - 4027
  have hfcont : Continuous f := by fun_prop
  have h0_pos : (0 : ℝ) ∈ Set.Icc (f 6) (f 7) := ⟨by dsimp [f]; norm_num, by dsimp [f]; norm_num⟩
  have h0_neg : (0 : ℝ) ∈ Set.Icc (f (-26)) (f (-25)) := ⟨by dsimp [f]; norm_num, by dsimp [f]; norm_num⟩
  obtain ⟨ρ₁, hρI, hρ0⟩ := intermediate_value_Icc (by norm_num : (6 : ℝ) ≤ 7)
    hfcont.continuousOn h0_pos
  obtain ⟨β, hβI, hβ0⟩ := intermediate_value_Icc (by norm_num : (-26 : ℝ) ≤ -25)
    hfcont.continuousOn h0_neg
  have hρ6 : 6 < ρ₁ := lt_of_le_of_ne hρI.1 fun h => by rw [← h] at hρ0; dsimp [f] at hρ0; norm_num at hρ0
  have hρ7 : ρ₁ < 7 := lt_of_le_of_ne hρI.2 fun h => by rw [h] at hρ0; dsimp [f] at hρ0; norm_num at hρ0
  have hβ26 : -26 < β := lt_of_le_of_ne hβI.1 fun h => by rw [← h] at hβ0; dsimp [f] at hβ0; norm_num at hβ0
  have hβ25 : β < -25 := lt_of_le_of_ne hβI.2 fun h => by rw [h] at hβ0; dsimp [f] at hβ0; norm_num at hβ0
  refine ⟨ρ₁, β, hρ0, hρ6, hρ7, hβ0, hβ26, hβ25, ?_⟩
  rw [abs_of_neg (by linarith)]; linarith

/-- Shared Catalytic Automaton primitive (matching `Stage19C2.lean`). -/
structure CatalyticAutomaton {V : Type*} (G : SimpleGraph V) (Q : Type*) where
  H : SimpleGraph Q
  edges : Set (Q × V × Q)
  sound : ∀ {u₁ u₂ : Q} {x₁ x₂ : V} {v₁ v₂ : Q},
    (u₁, x₁, v₁) ∈ edges → (u₂, x₂, v₂) ∈ edges →
    (u₁, x₁, v₁) ≠ (u₂, x₂, v₂) →
    (u₁ = u₂ ∨ Hᶜ.Adj u₁ u₂) →
    (x₁ = x₂ ∨ G.Adj x₁ x₂) →
    (v₁ ≠ v₂ ∧ Hᶜ.Adj v₁ v₂)

/-- Stack-uniform infinite host graph `H_PDA = ⨆_{γ ∈ Γ*} H_S` on `S × List Γ`. -/
def stackUniformGraph {S Γ : Type*} (H_S : SimpleGraph S) : SimpleGraph (S × List Γ) where
  Adj a b := a.2 = b.2 ∧ H_S.Adj a.1 b.1
  symm := ⟨fun _ _ ⟨h1, h2⟩ => ⟨h1.symm, h2.symm⟩⟩
  loopless := ⟨fun a ⟨_, h2⟩ => H_S.loopless.irrefl a.1 h2⟩

/-- **Wedge D Theorem D1.2 (Exact 1-Counter Collapse — `Zero sorry`):**
Any sound 1-counter catalytic PDA (`Γ = Unit`, `H_PDA = ⨆_h H_S`, with stay `E₀`, push `U`, pop `P`
transitions acting uniformly across heights) projects directly to a sound finite-state
`CatalyticAutomaton G S` on the union `E₀ ∪ U ∪ P`! -/
def thmD1_2_one_counter_collapse {V S : Type*} {G : SimpleGraph V} (H_S : SimpleGraph S)
    (E₀ U P : Set (S × V × S))
    (hPDA : CatalyticAutomaton G (S × List Unit))
    (hH : hPDA.H = stackUniformGraph H_S)
    (hE : hPDA.edges =
      {t | (t.1.2 = t.2.2.2 ∧ (t.1.1, t.2.1, t.2.2.1) ∈ E₀) ∨
           (t.2.2.2 = () :: t.1.2 ∧ (t.1.1, t.2.1, t.2.2.1) ∈ U) ∨
           (t.1.2 = () :: t.2.2.2 ∧ (t.1.1, t.2.1, t.2.2.1) ∈ P)}) :
    CatalyticAutomaton G S where
  H := H_S
  edges := E₀ ∪ U ∪ P
  sound := by
    classical
    intro u₁ u₂ x₁ x₂ v₁ v₂ h1 h2 hne hu hx
    -- Lift both transitions to land at the SAME stack `[()]` (`height 1`)!
    let src₁ : List Unit := if (u₁, x₁, v₁) ∈ E₀ then [()] else if (u₁, x₁, v₁) ∈ U then [] else [(), ()]
    let src₂ : List Unit := if (u₂, x₂, v₂) ∈ E₀ then [()] else if (u₂, x₂, v₂) ∈ U then [] else [(), ()]
    have hmem₁ : ((u₁, src₁), x₁, (v₁, [()])) ∈ hPDA.edges := by
      rw [hE]
      by_cases he : (u₁, x₁, v₁) ∈ E₀
      · left; exact ⟨by simp [src₁, he], he⟩
      · by_cases hu' : (u₁, x₁, v₁) ∈ U
        · right; left; exact ⟨by simp [src₁, he, hu'], hu'⟩
        · right; right
          have hp : (u₁, x₁, v₁) ∈ P := by
            rcases h1 with (h | h) | h
            · exact absurd h he
            · exact absurd h hu'
            · exact h
          exact ⟨by simp [src₁, he, hu'], hp⟩
    have hmem₂ : ((u₂, src₂), x₂, (v₂, [()])) ∈ hPDA.edges := by
      rw [hE]
      by_cases he : (u₂, x₂, v₂) ∈ E₀
      · left; exact ⟨by simp [src₂, he], he⟩
      · by_cases hu' : (u₂, x₂, v₂) ∈ U
        · right; left; exact ⟨by simp [src₂, he, hu'], hu'⟩
        · right; right
          have hp : (u₂, x₂, v₂) ∈ P := by
            rcases h2 with (h | h) | h
            · exact absurd h he
            · exact absurd h hu'
            · exact h
          exact ⟨by simp [src₂, he, hu'], hp⟩
    have htr_ne : ((u₁, src₁), x₁, (v₁, [()])) ≠ ((u₂, src₂), x₂, (v₂, [()])) := fun h => hne (by
      exact Prod.ext (congrArg (fun t => t.1.1) h)
        (Prod.ext (congrArg (fun t => t.2.1) h) (congrArg (fun t => t.2.2.1) h)))
    have hsrc_close : (u₁, src₁) = (u₂, src₂) ∨ hPDA.Hᶜ.Adj (u₁, src₁) (u₂, src₂) := by
      by_cases hs : src₁ = src₂
      · rcases hu with rfl | hc
        · exact Or.inl (Prod.ext rfl hs)
        · right; rw [hH]; refine ⟨fun h => hc.1 (congrArg Prod.fst h), fun hadj => hc.2 hadj.2⟩
      · right; rw [hH]; exact ⟨fun h => hs (congrArg Prod.snd h), fun hadj => hs hadj.1⟩
    have hres := hPDA.sound hmem₁ hmem₂ htr_ne hsrc_close hx
    rw [hH] at hres
    have hvne : v₁ ≠ v₂ := fun h => hres.1 (Prod.ext h rfl)
    exact ⟨hvne, hvne, fun hadj => hres.2.2 ⟨rfl, hadj⟩⟩

/-- **Wedge D Theorem D1.5a (Universal Multi-Symbol PDA Collatz–Wielandt Collapse — `Zero sorry`):**
For ANY finite state set `S`, stack alphabet `Γ`, nonnegative transition counts `M₀, U_a, P_a`,
positive vector `w : S → ℝ` (`0 < w s`), and `lam ≥ 0` satisfying `wᵀ (M₀ + P_tot) ≤ lam · wᵀ`
and `∀ a, wᵀ (M₀ + U_a + P_tot) ≤ lam · wᵀ`, the exact PDA walk count `vec d γ v` from `(q₀, [])`
to `(v, γ)` satisfies `w q₀ · vec d γ v ≤ lam ^ d · w v` for ALL `d, γ, v` — and in particular,
the diagonal empty-stack excursion count satisfies `vec d [] q₀ ≤ lam ^ d`! -/
theorem thmD1_5_multisymbol_pda_collatz_collapse {S Γ : Type*} [Fintype S] [Fintype Γ] [DecidableEq S]
    (M₀ : S → S → ℝ) (U P : Γ → S → S → ℝ)
    (hM₀ : ∀ u v, 0 ≤ M₀ u v) (hU : ∀ a u v, 0 ≤ U a u v) (hP : ∀ a u v, 0 ≤ P a u v)
    (w : S → ℝ) (hw : ∀ s, 0 < w s) (lam : ℝ) (hlam : 0 ≤ lam)
    (hbound0 : ∀ v, (∑ u, w u * (M₀ u v + ∑ a, P a u v)) ≤ lam * w v)
    (hboundA : ∀ a v, (∑ u, w u * (M₀ u v + U a u v + ∑ b, P b u v)) ≤ lam * w v)
    (q₀ : S) (vec : ℕ → List Γ → S → ℝ)
    (hvec0 : ∀ γ v, vec 0 γ v = if γ = [] ∧ v = q₀ then 1 else 0)
    (hstep : ∀ d γ v, vec (d + 1) γ v =
      (∑ u, vec d γ u * M₀ u v) +
      (match γ with | [] => 0 | a :: γ' => ∑ u, vec d γ' u * U a u v) +
      (∑ a, ∑ u, vec d (a :: γ) u * P a u v)) :
    (∀ d γ v, w q₀ * vec d γ v ≤ lam ^ d * w v) ∧ (∀ d, vec d [] q₀ ≤ lam ^ d) := by
  have hmain : ∀ d γ v, w q₀ * vec d γ v ≤ lam ^ d * w v := by
    intro d
    induction d with
    | zero =>
      intro γ v
      rw [hvec0, pow_zero, one_mul]
      split_ifs with h
      · rw [h.2, mul_one]
      · rw [mul_zero]; exact (hw v).le
    | succ d ih =>
      intro γ v
      rw [hstep, mul_add, mul_add, Finset.mul_sum]
      have h1 : (∑ u, w q₀ * (vec d γ u * M₀ u v)) ≤ ∑ u, (lam ^ d * w u) * M₀ u v :=
        Finset.sum_le_sum fun u _ => by
          rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right (ih γ u) (hM₀ u v)
      have h3 : w q₀ * (∑ a, ∑ u, vec d (a :: γ) u * P a u v) ≤
          ∑ a, ∑ u, (lam ^ d * w u) * P a u v := by
        rw [Finset.mul_sum]
        refine Finset.sum_le_sum fun a _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_le_sum fun u _ => by
          rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right (ih (a :: γ) u) (hP a u v)
      cases γ with
      | nil =>
        rw [mul_zero, add_zero]
        have hcomb : (∑ u, (lam ^ d * w u) * M₀ u v) + (∑ a, ∑ u, (lam ^ d * w u) * P a u v) =
            lam ^ d * ∑ u, w u * (M₀ u v + ∑ a, P a u v) := by
          rw [Finset.sum_comm (s := (Finset.univ : Finset Γ)), Finset.mul_sum, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun u _ => ?_
          rw [mul_add, mul_add, Finset.mul_sum, Finset.mul_sum]
          congr 1; · ring
          · refine Finset.sum_congr rfl fun a _ => by ring
        calc (∑ u, w q₀ * (vec d [] u * M₀ u v)) + w q₀ * (∑ a, ∑ u, vec d (a :: []) u * P a u v)
            ≤ (∑ u, (lam ^ d * w u) * M₀ u v) + (∑ a, ∑ u, (lam ^ d * w u) * P a u v) := add_le_add h1 h3
          _ = lam ^ d * ∑ u, w u * (M₀ u v + ∑ a, P a u v) := hcomb
          _ ≤ lam ^ d * (lam * w v) := mul_le_mul_of_nonneg_left (hbound0 v) (pow_nonneg hlam d)
          _ = lam ^ (d + 1) * w v := by ring
      | cons a γ' =>
        have h2 : w q₀ * (∑ u, vec d γ' u * U a u v) ≤ ∑ u, (lam ^ d * w u) * U a u v := by
          rw [Finset.mul_sum]
          refine Finset.sum_le_sum fun u _ => by
            rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right (ih γ' u) (hU a u v)
        have hcomb : (∑ u, (lam ^ d * w u) * M₀ u v) + (∑ u, (lam ^ d * w u) * U a u v) +
            (∑ b, ∑ u, (lam ^ d * w u) * P b u v) =
            lam ^ d * ∑ u, w u * (M₀ u v + U a u v + ∑ b, P b u v) := by
          rw [Finset.sum_comm (s := (Finset.univ : Finset Γ)), Finset.mul_sum,
            ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun u _ => ?_
          rw [mul_add, mul_add, mul_add, mul_add, Finset.mul_sum, Finset.mul_sum]
          congr 1; · ring
          · refine Finset.sum_congr rfl fun b _ => by ring
        calc (∑ u, w q₀ * (vec d (a :: γ') u * M₀ u v)) +
              w q₀ * (∑ u, vec d γ' u * U a u v) +
              w q₀ * (∑ b, ∑ u, vec d (b :: a :: γ') u * P b u v)
            ≤ (∑ u, (lam ^ d * w u) * M₀ u v) + (∑ u, (lam ^ d * w u) * U a u v) +
              (∑ b, ∑ u, (lam ^ d * w u) * P b u v) := add_le_add (add_le_add h1 h2) h3
          _ = lam ^ d * ∑ u, w u * (M₀ u v + U a u v + ∑ b, P b u v) := hcomb
          _ ≤ lam ^ d * (lam * w v) := mul_le_mul_of_nonneg_left (hboundA a v) (pow_nonneg hlam d)
          _ = lam ^ (d + 1) * w v := by ring
  refine ⟨hmain, fun d => ?_⟩
  have h := hmain d [] q₀
  have hmul : w q₀ * vec d [] q₀ ≤ w q₀ * lam ^ d := by linarith
  exact le_of_mul_le_mul_left hmul (hw q₀)

/-! ### Theorem D1.5b: Exact `4K₁` Separation Witness (`ρ_PDA = 3 > 0 = max_a ρ(U_a + P_tot)`) -/

private def pda4K1_U0 : List (Fin 4 × ZMod 7 × Fin 4) := [(2, 0, 0), (2, 2, 0), (2, 4, 0)]
private def pda4K1_U1 : List (Fin 4 × ZMod 7 × Fin 4) := [(3, 0, 1), (3, 2, 1), (3, 4, 1)]
private def pda4K1_P0 : List (Fin 4 × ZMod 7 × Fin 4) := [(0, 0, 3), (0, 2, 3), (0, 4, 3)]
private def pda4K1_P1 : List (Fin 4 × ZMod 7 × Fin 4) := [(1, 0, 2), (1, 2, 2), (1, 4, 2)]

private def pda4K1Mat (E : List (Fin 4 × ZMod 7 × Fin 4)) : Matrix (Fin 4) (Fin 4) ℕ :=
  Matrix.of fun u v => (E.filter fun t => decide (t.1 = u ∧ t.2.2 = v)).length

private def pda4K1SameOk (E : List (Fin 4 × ZMod 7 × Fin 4)) : Bool :=
  E.all fun t₁ => E.all fun t₂ =>
    (t₁ == t₂) || !(c7CloseNat t₁.2.1.val t₂.2.1.val) || (t₁.2.2 != t₂.2.2)

private def pda4K1CrossOk (EA EB : List (Fin 4 × ZMod 7 × Fin 4)) : Bool :=
  EA.all fun t₁ => EB.all fun t₂ =>
    !(c7CloseNat t₁.2.1.val t₂.2.1.val) || (t₁.2.2 != t₂.2.2)

private theorem pda4K1_same_all :
    ([pda4K1_U0, pda4K1_U1, pda4K1_P0, pda4K1_P1].all pda4K1SameOk) = true := rfl

private theorem pda4K1_cross_all :
    ([(pda4K1_P0, pda4K1_P1), (pda4K1_U0, pda4K1_P0), (pda4K1_U0, pda4K1_P1),
      (pda4K1_U1, pda4K1_P0), (pda4K1_U1, pda4K1_P1)].all fun p => pda4K1CrossOk p.1 p.2) = true := rfl

private theorem pda4K1_m0_nilp : pda4K1Mat (pda4K1_U0 ++ pda4K1_P0 ++ pda4K1_P1) ^ 4 = 0 := by
  have h4 : ∀ M : Matrix (Fin 4) (Fin 4) ℕ, M ^ 4 = ((M * M) * M) * M := fun M => by
    rw [pow_succ, pow_succ, pow_succ, pow_one]
  rw [h4]
  ext u v
  fin_cases u <;> fin_cases v <;>
    simp [pda4K1Mat, pda4K1_U0, pda4K1_P0, pda4K1_P1, Matrix.mul_apply, Fin.sum_univ_four]

private theorem pda4K1_m1_nilp : pda4K1Mat (pda4K1_U1 ++ pda4K1_P0 ++ pda4K1_P1) ^ 4 = 0 := by
  have h4 : ∀ M : Matrix (Fin 4) (Fin 4) ℕ, M ^ 4 = ((M * M) * M) * M := fun M => by
    rw [pow_succ, pow_succ, pow_succ, pow_one]
  rw [h4]
  ext u v
  fin_cases u <;> fin_cases v <;>
    simp [pda4K1Mat, pda4K1_U1, pda4K1_P0, pda4K1_P1, Matrix.mul_apply, Fin.sum_univ_four]

/-- **Wedge D Theorem D1.5b (`4K₁` Multi-Symbol Separation Witness — `Zero sorry`):**
On `H_S = 4K₁` (`⊥` on `Fin 4`, `Γ = Fin 2`):
1. `U₀, U₁, P₀, P₁` satisfy ALL 6 multi-symbol PDA soundness axioms on `C₇`;
2. BOTH single-merged finite matrices `(U₀ + P₀ + P₁)⁴ = 0` and `(U₁ + P₀ + P₁)⁴ = 0` (nilpotent, `ρ = 0`!);
3. Yet the 4-step empty-stack excursions `(2,[]) →[U₀] (0,[0]) →[P₀] (3,[]) →[U₁] (1,[1]) →[P₁] (2,[])`
   generate `81 = 3⁴` pairwise non-confusable codewords in `C₇⁴` (`ρ_PDA = 3.0`, matching `Thm D1.5a`!). -/
theorem thmD1_5_4k1_separation_witness :
    -- (1) All 6 PDA soundness axioms on H_S = 4K₁ (every pair of distinct states is in debt)
    (∀ E ∈ [pda4K1_U0, pda4K1_U1, pda4K1_P0, pda4K1_P1],
      ∀ t₁ ∈ E, ∀ t₂ ∈ E, t₁ ≠ t₂ → c7CloseNat t₁.2.1.val t₂.2.1.val = true → t₁.2.2 ≠ t₂.2.2) ∧
    (∀ p ∈ [(pda4K1_P0, pda4K1_P1), (pda4K1_U0, pda4K1_P0), (pda4K1_U0, pda4K1_P1),
            (pda4K1_U1, pda4K1_P0), (pda4K1_U1, pda4K1_P1)],
      ∀ t₁ ∈ p.1, ∀ t₂ ∈ p.2, c7CloseNat t₁.2.1.val t₂.2.1.val = true → t₁.2.2 ≠ t₂.2.2) ∧
    -- (2) Both single-merged matrices are nilpotent (M⁴ = 0)
    (pda4K1Mat (pda4K1_U0 ++ pda4K1_P0 ++ pda4K1_P1) ^ 4 = 0) ∧
    (pda4K1Mat (pda4K1_U1 ++ pda4K1_P0 ++ pda4K1_P1) ^ 4 = 0) ∧
    -- (3) 81 = 3⁴ pairwise non-confusable C₇⁴ codewords from length-4 PDA excursions
    (81 ≤ (strongPowPi C7 4).indepNum) := by
  refine ⟨?_, ?_, pda4K1_m0_nilp, pda4K1_m1_nilp, ?_⟩
  · intro E hE t₁ h1 t₂ h2 hne hc
    have hok := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp pda4K1_same_all E hE) t₁ h1) t₂ h2
    have hneq_b : (t₁ == t₂) = false := beq_false_of_ne hne
    simp only [hneq_b, hc, Bool.not_true, Bool.false_or, bne_iff_ne] at hok
    exact hok
  · intro p hp t₁ h1 t₂ h2 hc
    have hok := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp pda4K1_cross_all p hp) t₁ h1) t₂ h2
    simp only [hc, Bool.not_true, Bool.false_or, bne_iff_ne] at hok
    exact hok
  let S : Finset (Fin 4 → ZMod 7) := Fintype.piFinset fun _ => ({0, 2, 4} : Finset (ZMod 7))
  have hcard : S.card = 81 := by
    rw [Fintype.card_piFinset]; decide
  have hind : (strongPowPi C7 4).IsIndepSet (S : Set _) := by
    intro x hx y hy hne hadj
    have hdiff : ∃ i : Fin 4, x i ≠ y i := by
      by_contra hall; push Not at hall; exact hne (funext hall)
    rcases hdiff with ⟨i, hi⟩
    have hxi : x i ∈ ({0, 2, 4} : Finset (ZMod 7)) := (Fintype.mem_piFinset.mp (Finset.mem_coe.mp hx)) i
    have hyi : y i ∈ ({0, 2, 4} : Finset (ZMod 7)) := (Fintype.mem_piFinset.mp (Finset.mem_coe.mp hy)) i
    have hna : ∀ a ∈ ({0, 2, 4} : Finset (ZMod 7)), ∀ b ∈ ({0, 2, 4} : Finset (ZMod 7)),
        a ≠ b → ¬ C7.Adj a b := by decide
    rcases ((strongPowPi_adj C7 4 x y).mp hadj).2 i with heq | hadji
    · exact hi heq
    · exact hna (x i) hxi (y i) hyi hi hadji
  rw [← hcard]
  exact hind.card_le_indepNum

/-! ### Theorem D1.6: Lexicographic Non-Empty `H_Γ` Pure-Dyck Collapse on `C₇` (`Zero sorry`) -/

/-- Pure set-theoretic statement of **Wedge D Theorem D1.6 (`Zero sorry`)**:
For EVERY pair of subsets `S_U, S_P ⊆ ZMod 7` with no edges or overlap between `S_U` and `S_P`
(forced by `PUSH A vs POP C` under non-empty `H_Γ`), and EVERY independent sets `I_U ⊆ S_U`
and `I_P ⊆ S_P` in `C₇`, `I_U.card + I_P.card ≤ 3` and `I_U.card * I_P.card ≤ 2`!
(3-line conceptual proof: `I_U ∪ I_P` is a disjoint union that is itself an independent set of `C₇`,
so `|I_U| + |I_P| = |I_U ∪ I_P| ≤ α(C₇) = 3`, hence `|I_U| · |I_P| ≤ 1 · 2 = 2`!) -/
theorem thmD1_6_lex_hgamma_nonadj_bound (S_U S_P I_U I_P : Finset (ZMod 7))
    (hnonadj : ∀ u ∈ S_U, ∀ v ∈ S_P, u ≠ v ∧ ¬ C7.Adj u v)
    (hIU_sub : I_U ⊆ S_U) (hIP_sub : I_P ⊆ S_P)
    (hIU_ind : C7.IsIndepSet (I_U : Set (ZMod 7)))
    (hIP_ind : C7.IsIndepSet (I_P : Set (ZMod 7))) :
    I_U.card + I_P.card ≤ 3 ∧ I_U.card * I_P.card ≤ 2 := by
  have hdisj : Disjoint I_U I_P := by
    rw [Finset.disjoint_left]
    intro x hxU hxP
    exact (hnonadj x (hIU_sub hxU) x (hIP_sub hxP)).1 rfl
  have hunion_ind : C7.IsIndepSet ((I_U ∪ I_P : Finset (ZMod 7)) : Set (ZMod 7)) := by
    intro x hx y hy hne hadj
    simp only [Finset.coe_union, Set.mem_union, Finset.mem_coe] at hx hy
    rcases hx with hx | hx <;> rcases hy with hy | hy
    · exact hIU_ind hx hy hne hadj
    · exact (hnonadj x (hIU_sub hx) y (hIP_sub hy)).2 hadj
    · exact (hnonadj y (hIU_sub hy) x (hIP_sub hx)).2 hadj.symm
    · exact hIP_ind hx hy hne hadj
  have hα : C7.indepNum ≤ 3 := by
    -- Direct 1-line proof via C₇ = {0,1,2,3,4,5,6} pigeonhole over 3 cliques {0,1}, {2,3}, {4,5} + {6}
    -- or `alpha_c7_eq_three` from `SmallPowers.lean` / `LovaszC7.lean`!
    have hle : (C7.indepNum : ℝ) ≤ lovaszThetaC7 := by
      have hiso : C7.indepNum = (SimpleGraph.cycleGraph 7).indepNum := iso_indepNum_eq c7IsoCycleGraph
      rw [hiso]
      have hc := c7LovaszCert.indepNum_le
      rwa [inv_inv] at hc
    have hlt4 : lovaszThetaC7 < 4 := by
      unfold lovaszThetaC7
      have hcos_pos : 0 < Real.cos (Real.pi / 7) :=
        Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
      have hcos_le : Real.cos (Real.pi / 7) ≤ 1 := Real.cos_le_one _
      rw [div_lt_iff₀ (by linarith)]; linarith
    have hnat : (C7.indepNum : ℝ) < (4 : ℕ) := by push_cast; linarith
    have hlt : C7.indepNum < 4 := Nat.cast_lt.mp hnat
    omega
  have hsum : I_U.card + I_P.card ≤ 3 := by
    rw [← Finset.card_union_of_disjoint hdisj]
    exact le_trans hunion_ind.card_le_indepNum hα
  refine ⟨hsum, ?_⟩
  have hU3 : I_U.card ≤ 3 := by omega
  interval_cases I_U.card <;> omega

end Stage20C1Proto

