/-
  HaemersCbar7Exact.lean
  Standalone pure Lean 4.32.2 module (zero external imports, Init only).

  Topic: Exact 10-row rational certificate proving H_f^F(Cbar_7) = 7/3
         over every field, skew field / division ring, rational polymatroid,
         and II_1 von Neumann factor (every cancellative ordered additive
         commutative monoid with submodular Haemers rank axioms).

  Source certificate: p1_sl_w1 (Round 1, pod1_transplant / spectral_limits),
  Bucket 16 upgrade in MASTER_OBSTRUCTION_MAP_2026-12-20.md §8:
    3 instances of Theorem A21.2(u, v) at (0, 2), (0, 5), (3, 5)
    + 3 submodularity rows
    + 4 monotonicity rows
    => -6 * r(V) + 8 * one <= -6 * one
    => 14 * one <= 6 * r(V)
    =>  7 * one <= 3 * r(V)
    =>     r(V) >= 7/3.

  Main results (zero sorry, zero admit, zero native_decide, zero external imports):
  1. Graph `Cbar_7` on `Fin 7` (`cbar7Adj`), non-neighborhoods `nonNbr u = {u-1, u+1 mod 7}`,
     and exact bitmask encoding `toSubset : Nat -> Subset` (`0 <= m < 128`).
  2. Generic ordered additive commutative monoid (`OrdAddCommMonoid`) and cancellative
     extension (`OrdAddCancelCommMonoid`, covering `Nat`, `Int`, `QRat`, `R>=0`, and
     II_1 von Neumann factor dimension ranges).
  3. Submodular Haemers axioms (`SubmodHaemersAxioms`) and derived lemmas:
       - `singleton_eq`       : f {v} = one
       - `pair_nonadj_eq`     : u != v, u ~/_Cbar7 v => f {u, v} = 2 • one
       - `indep_eq`           : isIndep I => f I = |I| • one
       - `a21_2_universal`    : f (Nbar(u) ∩ Nbar(v)) + f (Nbar(u) ∪ Nbar(v)) + 2 • one
                                <= 2 • f(V)   (for ALL u, v : Fin 7, zero extra hypotheses!)
  4. Literal 10-row certificate (`cert10 : List CertRowKind`) matching p1_sl_w1 verbatim:
       - Kernel-verified balance check (`cert10_balance_ok`, pure `decide`):
         coeff(V) = -6, all other nonzero coeffs are on independent sets of Cbar_7
         with weighted cardinality sum = +8, RHS sum = -6.
       - Generic soundness theorem (`cert_sound`) over every `OrdAddCancelCommMonoid`.
       - Explicit individual row lemmas `row1_a21_0_2` .. `row10_mono_256` and manual
         combination `cbar7_cert10_manual_ineq`.
       - Exact signed-form theorem (`cbar7_cert10_signed_int`):
         `-6 * f(V) + 8 * d <= -6 * d`, implying `7 * d <= 3 * f(V)`.
  5. Instantiations & Corollaries:
       - Scaled `Nat` (`SubmodHaemersRank d f`): `14 * d <= 6 * f(V)` and `7 * d <= 3 * f(V)`.
       - Unit `Nat` (`d = 1`): `3 <= f(V)`.
       - Self-contained non-negative rationals `QRat`: `7/3 <= f(V)`.
       - Strict separation from Lovasz vartheta(Cbar_7) = 1 + sec(pi/7) = 2.109916...:
         `7/3 > 211/100`, plus algebraic proof `rho > 3/2 => 1 + 2/rho < 7/3` with
         `P(3/2) = -7/8 < 0 < 1 = P(2)` for `P(x) = x^3 - x^2 - 2x + 1`.
       - Complement duality product sanity check with `H_f^F(C_7) = 7/2`:
         `(7/2) * (7/3) = 49/6 > 7`.
  6. Exact Tightness (`triangleIncidence`, `d = 3`):
       - The 7 rotated triangles `T_i = {i, i+2, i+4 mod 7}` cover each vertex 3 times.
       - `triangleIncidence S = |{i : Fin 7 | T_i ∩ S != ∅}|` satisfies all
         `SubmodHaemersRank 3` axioms with `triangleIncidence univ = 7`
         (realized by the `k = 3` block Haemers matrix `M = B^T B` over every field).
       - Exact equality theorem `cbar7_haemers_exact_7_3`: H_f^F(Cbar_7) = 7/3.
  7. Necessity Counterexample (`uniformMatroid2 S = min(|S|, 2)`):
       - Satisfies `0 <= f(S) <= |S|`, `mono`, `submod`, `f(∅) = 0`, and `f(I) = |I|`
         for every independent set `I` of `Cbar_7` (since `alpha(Cbar_7) = 2`),
         yet `3 * f(V) = 6 < 7`. Hence `nonadj_add` is strictly necessary.
-/

namespace HaemersCbar7Exact

/-! ## Section 1: Finite Subsets of `Fin 7`, Bitmasks, and Graph `Cbar_7` -/

abbrev Subset := Fin 7 → Bool

namespace Subset

def empty : Subset := fun _ => false
def univ : Subset := fun _ => true
def singleton (v : Fin 7) : Subset := fun u => decide (u = v)
def pair (u v : Fin 7) : Subset := fun w => decide (w = u ∨ w = v)
def insert (v : Fin 7) (S : Subset) : Subset := fun u => decide (u = v) || S u
def union (A B : Subset) : Subset := fun u => A u || B u
def inter (A B : Subset) : Subset := fun u => A u && B u
def sub (A B : Subset) : Prop := ∀ u, A u = true → B u = true

theorem ext {A B : Subset} (h : ∀ u, A u = B u) : A = B := funext h
theorem sub_refl (A : Subset) : sub A A := fun _ h => h
theorem sub_univ (A : Subset) : sub A univ := fun _ _ => rfl

def cardAux (f : Nat → Bool) : Nat → Nat
  | 0 => 0
  | m + 1 => cardAux f m + (if f m then 1 else 0)

def card (S : Subset) : Nat :=
  cardAux (fun k => if hk : k < 7 then S ⟨k, hk⟩ else false) 7

theorem cardAux_congr {f g : Nat → Bool} :
    ∀ m, (∀ k < m, f k = g k) → cardAux f m = cardAux g m
  | 0, _ => rfl
  | m + 1, h => by
    simp only [cardAux]
    rw [cardAux_congr m (fun k hk => h k (by omega)), h m (by omega)]

theorem cardAux_false : ∀ m, cardAux (fun _ => false) m = 0
  | 0 => rfl
  | m + 1 => by simp [cardAux, cardAux_false m]

theorem cardAux_mono {f g : Nat → Bool} :
    ∀ m, (∀ k < m, f k = true → g k = true) → cardAux f m ≤ cardAux g m
  | 0, _ => Nat.le_refl 0
  | m + 1, h => by
    simp only [cardAux]
    have ih := cardAux_mono m (fun k hk => h k (by omega))
    have hm : (if f m then 1 else 0) ≤ (if g m then 1 else 0) := by
      cases hf : f m
      · simp
      · simp [h m (by omega) hf]
    omega

theorem cardAux_add_one_at {f : Nat → Bool} (j : Nat) :
    ∀ m, f j = false →
      cardAux (fun k => decide (k = j) || f k) m =
        cardAux f m + (if j < m then 1 else 0)
  | 0, _ => by simp [cardAux]
  | m + 1, hfj => by
    simp only [cardAux]
    rw [cardAux_add_one_at j m hfj]
    by_cases hjm : j = m
    · subst hjm; simp [hfj]
    · by_cases hlt : j < m
      · have hne : m ≠ j := fun h => hjm h.symm
        have hlt' : j < m + 1 := by omega
        simp [hne, hlt, hlt']; omega
      · have hne : m ≠ j := fun h => hjm h.symm
        have hnlt' : ¬(j < m + 1) := by omega
        simp [hne, hlt, hnlt']

theorem cardAux_union_add_inter (f g : Nat → Bool) :
    ∀ m, cardAux (fun k => f k || g k) m + cardAux (fun k => f k && g k) m =
      cardAux f m + cardAux g m
  | 0 => rfl
  | m + 1 => by
    simp only [cardAux]
    have ih := cardAux_union_add_inter f g m
    by_cases hf : f m = true <;> by_cases hg : g m = true <;> simp [hf, hg] <;> omega

theorem cardAux_eq_zero_of_all_false {f : Nat → Bool} :
    ∀ m, cardAux f m = 0 → ∀ k < m, f k = false
  | 0, _, _, hk => by omega
  | m + 1, h, k, hk => by
    simp only [cardAux] at h
    have h1 : cardAux f m = 0 := by omega
    have h2 : (if f m then 1 else 0) = 0 := by omega
    by_cases hkm : k = m
    · subst hkm; cases hf : f k <;> simp [hf] at h2 ⊢
    · exact cardAux_eq_zero_of_all_false m h1 k (by omega)

theorem cardAux_exists_true {f : Nat → Bool} :
    ∀ m, cardAux f m > 0 → ∃ k < m, f k = true
  | 0, h => by simp [cardAux] at h
  | m + 1, h => by
    simp only [cardAux] at h
    cases hf : f m
    · simp [hf] at h
      obtain ⟨k, hk, hfk⟩ := cardAux_exists_true m h
      exact ⟨k, by omega, hfk⟩
    · exact ⟨m, by omega, hf⟩

theorem cardAux_insert_false_eq {f : Nat → Bool} (v : Nat) (m : Nat)
    (hv : v < m) (hfv : f v = true) :
    cardAux f m = cardAux (fun k => if k = v then false else f k) m + 1 := by
  let g : Nat → Bool := fun k => if k = v then false else f k
  have hg_v : g v = false := by simp [g]
  have heq : cardAux (fun k => decide (k = v) || g k) m = cardAux f m := by
    apply cardAux_congr; intro k _
    by_cases hkv : k = v
    · subst hkv; simp [g, hfv]
    · simp [g, hkv]
  have hadd := cardAux_add_one_at (f := g) v m hg_v
  rw [heq] at hadd; simp [hv] at hadd; exact hadd

theorem card_empty : card empty = 0 := by
  unfold card
  have h : cardAux (fun k => if hk : k < 7 then empty ⟨k, hk⟩ else false) 7 =
           cardAux (fun _ => false) 7 := by
    apply cardAux_congr; intro k hk; simp [empty, hk]
  rw [h, cardAux_false]

theorem card_mono {A B : Subset} (h : sub A B) : card A ≤ card B := by
  unfold card
  apply cardAux_mono; intro k hk hA
  simp [hk] at hA ⊢; exact h ⟨k, hk⟩ hA

theorem card_insert_of_not_mem (v : Fin 7) (S : Subset) (hv : S v = false) :
    card (insert v S) = card S + 1 := by
  unfold card
  let f : Nat → Bool := fun k => if hk : k < 7 then S ⟨k, hk⟩ else false
  have hfv : f v.val = false := by simp [f, v.isLt, hv]
  have heq : cardAux (fun k => if hk : k < 7 then insert v S ⟨k, hk⟩ else false) 7 =
             cardAux (fun k => decide (k = v.val) || f k) 7 := by
    apply cardAux_congr; intro k hk
    simp [insert, f, hk, Fin.ext_iff]
  rw [heq, cardAux_add_one_at v.val 7 hfv]; simp [v.isLt, f]

theorem card_remove_mem (v : Fin 7) (S : Subset) (hv : S v = true) :
    card (fun u => if u = v then false else S u) + 1 = card S := by
  unfold card
  let f : Nat → Bool := fun k => if hk : k < 7 then S ⟨k, hk⟩ else false
  have hfv : f v.val = true := by simp [f, v.isLt, hv]
  have hmain := cardAux_insert_false_eq (f := f) v.val 7 v.isLt hfv
  have heq : cardAux (fun k => if hk : k < 7 then (if (⟨k, hk⟩ : Fin 7) = v then false else S ⟨k, hk⟩) else false) 7 =
             cardAux (fun k => if k = v.val then false else f k) 7 := by
    apply cardAux_congr; intro k hk
    by_cases hkv : k = v.val
    · have : (⟨k, hk⟩ : Fin 7) = v := Fin.ext hkv
      simp [hkv]
    · have : (⟨k, hk⟩ : Fin 7) ≠ v := fun h => hkv (congrArg Fin.val h)
      simp [f, hk, hkv, this]
  rw [heq]; exact hmain.symm

theorem card_eq_zero_iff (S : Subset) : card S = 0 → S = empty := by
  intro h; apply ext; intro u
  have := cardAux_eq_zero_of_all_false 7 h u.val u.isLt
  simp [u.isLt] at this; exact this

theorem card_pos_exists (S : Subset) (h : card S > 0) : ∃ v : Fin 7, S v = true := by
  obtain ⟨k, hk, hfk⟩ := cardAux_exists_true 7 h
  simp [hk] at hfk; exact ⟨⟨k, hk⟩, hfk⟩

theorem card_union_add_inter (A B : Subset) :
    card (union A B) + card (inter A B) = card A + card B := by
  unfold card
  let f : Nat → Bool := fun k => if hk : k < 7 then A ⟨k, hk⟩ else false
  let g : Nat → Bool := fun k => if hk : k < 7 then B ⟨k, hk⟩ else false
  have h1 : cardAux (fun k => if hk : k < 7 then union A B ⟨k, hk⟩ else false) 7 =
            cardAux (fun k => f k || g k) 7 := by
    apply cardAux_congr; intro k hk; simp [union, f, g, hk]
  have h2 : cardAux (fun k => if hk : k < 7 then inter A B ⟨k, hk⟩ else false) 7 =
            cardAux (fun k => f k && g k) 7 := by
    apply cardAux_congr; intro k hk; simp [inter, f, g, hk]
  rw [h1, h2]; exact cardAux_union_add_inter f g 7

end Subset

/-! ### Graph `C_7` and complement `Cbar_7` on `Fin 7` -/

def rot (i : Fin 7) (offset : Nat) : Fin 7 :=
  ⟨(i.val + offset) % 7, Nat.mod_lt _ (by omega)⟩

def c7Adj (u v : Fin 7) : Bool :=
  let d := (v.val + 7 - u.val) % 7
  d == 1 || d == 6

def cbar7Adj (u v : Fin 7) : Bool :=
  u != v && !c7Adj u v

theorem cbar7Adj_irrefl (u : Fin 7) : cbar7Adj u u = false := by
  revert u; decide

theorem cbar7Adj_symm (u v : Fin 7) : cbar7Adj u v = cbar7Adj v u := by
  revert u v; decide

def nonAdjTo (v : Fin 7) (S : Subset) : Prop :=
  S v = false ∧ ∀ u, S u = true → cbar7Adj u v = false

def isIndep (I : Subset) : Prop :=
  ∀ u v, I u = true → I v = true → cbar7Adj u v = false

/-- Open non-neighborhood of `u` in `Cbar_7`: `{w | w ≠ u ∧ ¬cbar7Adj u w} = {u-1, u+1 mod 7}`. -/
def nonNbr (u : Fin 7) : Subset :=
  fun w => w != u && !cbar7Adj u w

theorem nonNbr_nonAdjTo (u : Fin 7) : nonAdjTo u (nonNbr u) := by
  constructor
  · simp [nonNbr]
  · intro w hw
    simp [nonNbr] at hw
    rw [cbar7Adj_symm]
    exact hw.2

/-! ### Bitmask representation (`0 ≤ m < 128`) -/

def maskBit (m : Nat) (v : Fin 7) : Bool :=
  ((m >>> v.val) &&& 1) == 1

def toSubset (m : Nat) : Subset := fun v => maskBit m v

def toMask (S : Subset) : Nat :=
  (if S ⟨0, by omega⟩ then 1 else 0) +
  (if S ⟨1, by omega⟩ then 2 else 0) +
  (if S ⟨2, by omega⟩ then 4 else 0) +
  (if S ⟨3, by omega⟩ then 8 else 0) +
  (if S ⟨4, by omega⟩ then 16 else 0) +
  (if S ⟨5, by omega⟩ then 32 else 0) +
  (if S ⟨6, by omega⟩ then 64 else 0)

def popcount (m : Nat) : Nat :=
  (if maskBit m ⟨0, by omega⟩ then 1 else 0) +
  (if maskBit m ⟨1, by omega⟩ then 1 else 0) +
  (if maskBit m ⟨2, by omega⟩ then 1 else 0) +
  (if maskBit m ⟨3, by omega⟩ then 1 else 0) +
  (if maskBit m ⟨4, by omega⟩ then 1 else 0) +
  (if maskBit m ⟨5, by omega⟩ then 1 else 0) +
  (if maskBit m ⟨6, by omega⟩ then 1 else 0)

def maskSub (a b : Nat) : Bool := (a &&& b) == a

def isIndepMask (m : Nat) : Bool :=
  (List.finRange 7).all fun u =>
    (List.finRange 7).all fun v =>
      !(maskBit m u && maskBit m v) || !cbar7Adj u v

theorem maskBit_eq_mod (m : Nat) (v : Fin 7) :
    maskBit m v = ((m / 2 ^ v.val) % 2 == 1) := by
  unfold maskBit
  rw [Nat.shiftRight_eq_div_pow, Nat.and_one_is_mod]

theorem toSubset_mask_eq (m : Nat) (hm : m < 128) : toMask (toSubset m) = m := by
  have h : ∀ x : Fin 128, toMask (toSubset x.val) = x.val := by decide
  exact h ⟨m, hm⟩

theorem maskBit_eq_testBit (m : Nat) (v : Fin 7) :
    maskBit m v = m.testBit v.val := by
  unfold maskBit Nat.testBit
  rw [Nat.and_comm 1 (m >>> v.val)]
  have h : (m >>> v.val) &&& 1 ≤ 1 := Nat.and_le_right
  generalize (m >>> v.val) &&& 1 = x at h ⊢
  match x with
  | 0 => rfl
  | 1 => rfl
  | _ + 2 => omega

theorem maskBit_or (a b : Nat) (v : Fin 7) :
    maskBit (a ||| b) v = (maskBit a v || maskBit b v) := by
  rw [maskBit_eq_testBit, maskBit_eq_testBit, maskBit_eq_testBit]
  exact Nat.testBit_or a b v.val

theorem maskBit_and (a b : Nat) (v : Fin 7) :
    maskBit (a &&& b) v = (maskBit a v && maskBit b v) := by
  rw [maskBit_eq_testBit, maskBit_eq_testBit, maskBit_eq_testBit]
  exact Nat.testBit_and a b v.val

theorem toSubset_or (a b : Nat) :
    toSubset (a ||| b) = Subset.union (toSubset a) (toSubset b) := by
  apply Subset.ext; intro v; exact maskBit_or a b v

theorem toSubset_and (a b : Nat) :
    toSubset (a &&& b) = Subset.inter (toSubset a) (toSubset b) := by
  apply Subset.ext; intro v; exact maskBit_and a b v

theorem toSubset_sub_of_maskSub {a b : Nat} (h : maskSub a b = true) :
    Subset.sub (toSubset a) (toSubset b) := by
  intro v hv
  unfold maskSub at h
  have hab : (a &&& b) = a := eq_of_beq h
  have : maskBit (a &&& b) v = true := by rw [hab]; exact hv
  rw [maskBit_and] at this
  exact (Bool.and_eq_true _ _).mp this |>.2

theorem toSubset_127 : toSubset 127 = Subset.univ := by
  apply Subset.ext; intro v
  revert v; decide

theorem card_toSubset_eq_popcount (m : Nat) :
    Subset.card (toSubset m) = popcount m := by
  unfold Subset.card Subset.cardAux toSubset popcount
  change ((((((0 + (if maskBit m ⟨0, _⟩ then 1 else 0)) +
    (if maskBit m ⟨1, _⟩ then 1 else 0)) +
    (if maskBit m ⟨2, _⟩ then 1 else 0)) +
    (if maskBit m ⟨3, _⟩ then 1 else 0)) +
    (if maskBit m ⟨4, _⟩ then 1 else 0)) +
    (if maskBit m ⟨5, _⟩ then 1 else 0)) +
    (if maskBit m ⟨6, _⟩ then 1 else 0) = _
  rw [Nat.zero_add]

theorem isIndep_of_isIndepMask {m : Nat} (h : isIndepMask m = true) :
    isIndep (toSubset m) := by
  intro u v hu hv
  unfold isIndepMask at h
  have hu' := List.all_eq_true.mp h u (List.mem_finRange u)
  have hv' := List.all_eq_true.mp hu' v (List.mem_finRange v)
  simp only [toSubset] at hu hv
  simp [hu, hv] at hv'
  exact hv'

theorem toMask_lt_128 (S : Subset) : toMask S < 128 := by
  unfold toMask
  cases S ⟨0, by omega⟩ <;> cases S ⟨1, by omega⟩ <;> cases S ⟨2, by omega⟩ <;>
  cases S ⟨3, by omega⟩ <;> cases S ⟨4, by omega⟩ <;> cases S ⟨5, by omega⟩ <;>
  cases S ⟨6, by omega⟩ <;> decide

theorem toSubset_toMask (S : Subset) : toSubset (toMask S) = S := by
  have hbit : ∀ (b0 b1 b2 b3 b4 b5 b6 : Bool) (u : Fin 7),
      maskBit ((if b0 then 1 else 0) + (if b1 then 2 else 0) + (if b2 then 4 else 0) +
               (if b3 then 8 else 0) + (if b4 then 16 else 0) + (if b5 then 32 else 0) +
               (if b6 then 64 else 0)) u =
      (match u.val with
       | 0 => b0 | 1 => b1 | 2 => b2 | 3 => b3
       | 4 => b4 | 5 => b5 | _ => b6) := by
    decide
  apply Subset.ext; intro v
  unfold toSubset toMask
  have := hbit (S ⟨0, by omega⟩) (S ⟨1, by omega⟩) (S ⟨2, by omega⟩) (S ⟨3, by omega⟩)
               (S ⟨4, by omega⟩) (S ⟨5, by omega⟩) (S ⟨6, by omega⟩) v
  rw [this]
  match v with
  | ⟨0, _⟩ | ⟨1, _⟩ | ⟨2, _⟩ | ⟨3, _⟩ | ⟨4, _⟩ | ⟨5, _⟩ | ⟨6, _⟩ => rfl

/-! ## Section 2: Ordered Additive Commutative Monoids (with Cancellation) -/

def natMulAux {M : Type u} [Add M] [Zero M] : Nat → M → M
  | 0, _ => 0
  | k + 1, a => natMulAux k a + a

class OrdAddCommMonoid (M : Type u) extends Add M, Zero M, LE M where
  add_assoc : ∀ a b c : M, (a + b) + c = a + (b + c)
  add_comm : ∀ a b : M, a + b = b + a
  zero_add : ∀ a : M, 0 + a = a
  le_refl : ∀ a : M, a ≤ a
  le_trans : ∀ {a b c : M}, a ≤ b → b ≤ c → a ≤ c
  add_le_add : ∀ {a b c d : M}, a ≤ b → c ≤ d → a + c ≤ b + d

class OrdAddCancelCommMonoid (M : Type u) extends OrdAddCommMonoid M where
  le_of_add_le_add_left : ∀ {a b c : M}, a + b ≤ a + c → b ≤ c

namespace OrdAddCommMonoid

variable {M : Type u} [OrdAddCommMonoid M]

def nsmul (k : Nat) (a : M) : M := natMulAux k a

theorem add_zero (a : M) : a + 0 = a := by
  rw [add_comm, zero_add]

theorem nsmul_zero (a : M) : nsmul 0 a = 0 := rfl
theorem nsmul_succ (k : Nat) (a : M) : nsmul (k + 1) a = nsmul k a + a := rfl

theorem nsmul_one (a : M) : nsmul 1 a = a := by
  simp [nsmul, natMulAux, zero_add]

theorem nsmul_two (a : M) : nsmul 2 a = a + a := by
  simp [nsmul, natMulAux, zero_add]

theorem nsmul_add_left (j k : Nat) (a : M) :
    nsmul (j + k) a = nsmul j a + nsmul k a := by
  induction k with
  | zero => simp [nsmul_zero, add_zero]
  | succ k ih =>
    rw [Nat.add_succ, nsmul_succ, ih, nsmul_succ, add_assoc]

theorem nsmul_add_right (k : Nat) (a b : M) :
    nsmul k (a + b) = nsmul k a + nsmul k b := by
  induction k with
  | zero => simp [nsmul_zero, zero_add]
  | succ k ih =>
    rw [nsmul_succ, ih, nsmul_succ, nsmul_succ]
    rw [add_assoc (nsmul k a) (nsmul k b) (a + b),
        ← add_assoc (nsmul k b) a b,
        add_comm (nsmul k b) a,
        add_assoc a (nsmul k b) b,
        ← add_assoc (nsmul k a) a (nsmul k b + b)]

theorem nsmul_mul (j k : Nat) (a : M) :
    nsmul (j * k) a = nsmul j (nsmul k a) := by
  induction j with
  | zero => simp [nsmul_zero]
  | succ j ih =>
    rw [Nat.succ_mul, nsmul_add_left, ih, nsmul_succ]

theorem nsmul_le_nsmul (k : Nat) {a b : M} (h : a ≤ b) :
    nsmul k a ≤ nsmul k b := by
  induction k with
  | zero => exact le_refl 0
  | succ k ih => exact add_le_add ih h

theorem add_le_add_left (c : M) {a b : M} (h : a ≤ b) : c + a ≤ c + b :=
  add_le_add (le_refl c) h

theorem add_le_add_right (c : M) {a b : M} (h : a ≤ b) : a + c ≤ b + c :=
  add_le_add h (le_refl c)

def sumNat (g : Nat → M) : Nat → M
  | 0 => 0
  | m + 1 => sumNat g m + g m

theorem sumNat_zero_fn : ∀ m, sumNat (fun _ => (0 : M)) m = 0
  | 0 => rfl
  | m + 1 => by simp [sumNat, sumNat_zero_fn m, add_zero]

theorem sumNat_congr {f g : Nat → M} :
    ∀ m, (∀ k < m, f k = g k) → sumNat f m = sumNat g m
  | 0, _ => rfl
  | m + 1, h => by
    simp only [sumNat]
    rw [sumNat_congr m (fun k hk => h k (by omega)), h m (by omega)]

theorem sumNat_add (f g : Nat → M) :
    ∀ m, sumNat (fun k => f k + g k) m = sumNat f m + sumNat g m
  | 0 => (zero_add (0 : M)).symm
  | m + 1 => by
    simp only [sumNat]
    rw [sumNat_add f g m]
    rw [add_assoc (sumNat f m) (sumNat g m) (f m + g m),
        ← add_assoc (sumNat g m) (f m) (g m),
        add_comm (sumNat g m) (f m),
        add_assoc (f m) (sumNat g m) (g m),
        ← add_assoc (sumNat f m) (f m) (sumNat g m + g m)]

theorem sumNat_le {f g : Nat → M} :
    ∀ m, (∀ k < m, f k ≤ g k) → sumNat f m ≤ sumNat g m
  | 0, _ => le_refl 0
  | m + 1, h => add_le_add (sumNat_le m (fun k hk => h k (by omega))) (h m (by omega))

theorem sumNat_single (N idx : Nat) (hidx : idx < N) (g : Nat → M) :
    sumNat (fun k => if k = idx then g k else 0) N = g idx := by
  induction N with
  | zero => omega
  | succ N ih =>
    simp only [sumNat]
    by_cases h : N = idx
    · subst h
      have hz : sumNat (fun k => if k = N then g k else 0) N = 0 := by
        rw [sumNat_congr N (g := fun _ => 0) (fun k hk => by simp [show k ≠ N by omega])]
        exact sumNat_zero_fn N
      rw [hz, zero_add]; simp
    · have hlt : idx < N := by omega
      rw [ih hlt]; simp [h, add_zero]

def sumFin (n : Nat) (g : Fin n → M) : M :=
  sumNat (fun k => if hk : k < n then g ⟨k, hk⟩ else 0) n

theorem sumFin_add (n : Nat) (f g : Fin n → M) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  unfold sumFin
  have h : sumNat (fun k => if hk : k < n then f ⟨k, hk⟩ + g ⟨k, hk⟩ else 0) n =
           sumNat (fun k => (if hk : k < n then f ⟨k, hk⟩ else 0) +
                            (if hk : k < n then g ⟨k, hk⟩ else 0)) n := by
    apply sumNat_congr; intro k hk; simp [hk]
  rw [h, sumNat_add]

theorem sumFin_le (n : Nat) {f g : Fin n → M} (h : ∀ i, f i ≤ g i) :
    sumFin n f ≤ sumFin n g := by
  unfold sumFin
  apply sumNat_le; intro k hk; simp [hk]; exact h ⟨k, hk⟩

end OrdAddCommMonoid

namespace OrdAddCancelCommMonoid

variable {M : Type u} [OrdAddCancelCommMonoid M]

theorem le_of_add_le_add_right {a b c : M} (h : a + c ≤ b + c) : a ≤ b := by
  rw [OrdAddCommMonoid.add_comm a c, OrdAddCommMonoid.add_comm b c] at h
  exact le_of_add_le_add_left h

end OrdAddCancelCommMonoid

instance : OrdAddCancelCommMonoid Nat where
  add_assoc := Nat.add_assoc
  add_comm := Nat.add_comm
  zero_add := Nat.zero_add
  le_refl := Nat.le_refl
  le_trans := Nat.le_trans
  add_le_add := Nat.add_le_add
  le_of_add_le_add_left := fun h => Nat.le_of_add_le_add_left h

instance : OrdAddCancelCommMonoid Int where
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  le_refl := Int.le_refl
  le_trans := Int.le_trans
  add_le_add := Int.add_le_add
  le_of_add_le_add_left := fun h => Int.le_of_add_le_add_left h

theorem nat_nsmul_eq (k a : Nat) : OrdAddCommMonoid.nsmul k a = k * a := by
  induction k with
  | zero => simp [OrdAddCommMonoid.nsmul_zero]
  | succ k ih =>
    rw [OrdAddCommMonoid.nsmul_succ, ih, Nat.succ_mul]

theorem int_nsmul_eq (k : Nat) (a : Int) : OrdAddCommMonoid.nsmul k a = (k : Int) * a := by
  induction k with
  | zero => simp [OrdAddCommMonoid.nsmul_zero]
  | succ k ih =>
    rw [OrdAddCommMonoid.nsmul_succ, ih]
    simp [Int.add_mul, Int.one_mul]

/-! ## Section 3: Submodular Haemers Axioms and Derived Theorem A21.2 -/

/--
  Universal submodular Haemers rank axioms on `Cbar_7` over an ordered additive
  commutative monoid `(M, +, 0, ≤)` with unit `one`.
  Holds verbatim for the row-rank function `f(S) = rk(M[S, V])` of any block Haemers
  matrix representation (`M_{vv} = I_d`, `M_{uv} = 0` for non-edges `u ≁ v`) over:
    - every commutative field `𝔽`,
    - every skew field / division ring `𝔻`,
    - every `II_1` von Neumann factor (real-valued normalized dimension),
    - every rational polymatroid satisfying non-neighbor additivity.
-/
structure SubmodHaemersAxioms (M : Type u) [OrdAddCommMonoid M]
    (one : M) (f : Subset → M) : Prop where
  nonneg : ∀ S, 0 ≤ f S
  le_card : ∀ S, f S ≤ OrdAddCommMonoid.nsmul (Subset.card S) one
  mono : ∀ {S T}, Subset.sub S T → f S ≤ f T
  submod : ∀ S T, f (Subset.union S T) + f (Subset.inter S T) ≤ f S + f T
  empty_eq : f Subset.empty = 0
  nonadj_add : ∀ v S, nonAdjTo v S → f (Subset.insert v S) = f S + one

namespace SubmodHaemersAxioms

variable {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}

theorem singleton_eq (hf : SubmodHaemersAxioms M one f) (v : Fin 7) :
    f (Subset.singleton v) = one := by
  have heq : Subset.singleton v = Subset.insert v Subset.empty := by
    apply Subset.ext; intro u; simp [Subset.singleton, Subset.insert, Subset.empty]
  have hna : nonAdjTo v Subset.empty := ⟨rfl, fun _ h => by simp [Subset.empty] at h⟩
  rw [heq, hf.nonadj_add v Subset.empty hna, hf.empty_eq, OrdAddCommMonoid.zero_add]

theorem indep_eq_aux (hf : SubmodHaemersAxioms M one f) :
    ∀ m (I : Subset), Subset.card I = m → isIndep I →
      f I = OrdAddCommMonoid.nsmul m one
  | 0, I, hcard, _ => by
    rw [Subset.card_eq_zero_iff I hcard, hf.empty_eq]; rfl
  | m + 1, I, hcard, hind => by
    obtain ⟨v, hv⟩ := Subset.card_pos_exists I (by omega)
    let I' : Subset := fun u => if u = v then false else I u
    have hrem : Subset.card I' + 1 = Subset.card I := Subset.card_remove_mem v I hv
    have hcard' : Subset.card I' = m := by omega
    have hind' : isIndep I' := by
      intro u w hu hw
      simp only [I'] at hu hw
      by_cases h1 : u = v <;> simp [h1] at hu
      by_cases h2 : w = v <;> simp [h2] at hw
      exact hind u w hu hw
    have hna : nonAdjTo v I' := by
      refine ⟨by simp [I'], fun u hu => ?_⟩
      simp only [I'] at hu
      by_cases h1 : u = v <;> simp [h1] at hu
      exact hind u v hu hv
    have heq : Subset.insert v I' = I := by
      apply Subset.ext; intro u
      simp only [Subset.insert, I']
      by_cases h1 : u = v
      · subst h1; simp [hv]
      · simp [h1]
    rw [← heq, hf.nonadj_add v I' hna, hf.indep_eq_aux m I' hcard' hind',
        OrdAddCommMonoid.nsmul_succ]

theorem indep_eq (hf : SubmodHaemersAxioms M one f) (I : Subset) (hind : isIndep I) :
    f I = OrdAddCommMonoid.nsmul (Subset.card I) one :=
  hf.indep_eq_aux (Subset.card I) I rfl hind

theorem nonNbr_add_one_le_univ (hf : SubmodHaemersAxioms M one f) (u : Fin 7) :
    f (nonNbr u) + one ≤ f Subset.univ := by
  have h := hf.nonadj_add u (nonNbr u) (nonNbr_nonAdjTo u)
  rw [← h]
  exact hf.mono (Subset.sub_univ _)

/--
  **Theorem A21.2 (Cycle 21), derived directly from `SubmodHaemersAxioms`:**
  For every pair `u, v : Fin 7`,
    `f (Nbar(u) ∩ Nbar(v)) + f (Nbar(u) ∪ Nbar(v)) + 2 • one ≤ 2 • f(V)`.
  (In matrix terms, `U_{Nbar(u)} ⊆ W_u = {x ∈ col(M) : x_u = 0}` with
   `codim(W_u) = d`, and Grassmann's formula gives the same bound.
   Here it follows in 4 lines directly from `nonadj_add`, `mono`, and `submod`!)
-/
theorem a21_2_universal (hf : SubmodHaemersAxioms M one f) (u v : Fin 7) :
    f (Subset.inter (nonNbr u) (nonNbr v)) +
    f (Subset.union (nonNbr u) (nonNbr v)) +
    OrdAddCommMonoid.nsmul 2 one ≤
      OrdAddCommMonoid.nsmul 2 (f Subset.univ) := by
  have hsub := hf.submod (nonNbr u) (nonNbr v)
  rw [OrdAddCommMonoid.add_comm] at hsub
  have hu := hf.nonNbr_add_one_le_univ u
  have hv := hf.nonNbr_add_one_le_univ v
  have h1 : f (Subset.inter (nonNbr u) (nonNbr v)) +
            f (Subset.union (nonNbr u) (nonNbr v)) +
            (one + one) ≤
            (f (nonNbr u) + f (nonNbr v)) + (one + one) :=
    OrdAddCommMonoid.add_le_add_right (one + one) hsub
  have hrw : (f (nonNbr u) + f (nonNbr v)) + (one + one) =
             (f (nonNbr u) + one) + (f (nonNbr v) + one) := by
    rw [OrdAddCommMonoid.add_assoc (f (nonNbr u)) (f (nonNbr v)) (one + one),
        ← OrdAddCommMonoid.add_assoc (f (nonNbr v)) one one,
        OrdAddCommMonoid.add_comm (f (nonNbr v)) one,
        OrdAddCommMonoid.add_assoc one (f (nonNbr v)) one,
        ← OrdAddCommMonoid.add_assoc (f (nonNbr u)) one (f (nonNbr v) + one),
        OrdAddCommMonoid.add_comm one (f (nonNbr v))]
  have h2 : (f (nonNbr u) + one) + (f (nonNbr v) + one) ≤ f Subset.univ + f Subset.univ :=
    OrdAddCommMonoid.add_le_add hu hv
  rw [OrdAddCommMonoid.nsmul_two one, OrdAddCommMonoid.nsmul_two (f Subset.univ)]
  exact OrdAddCommMonoid.le_trans h1 (by rw [hrw]; exact h2)

end SubmodHaemersAxioms

/-! ## Section 4: The Exact 10-Row Rational Certificate (`p1_sl_w1`) -/

inductive CertRowKind where
  | a21_2 (u v : Fin 7)
  | submod (A B : Nat)
  | mono (S T : Nat)
  deriving Repr

/-- Exact 10-row certificate from `p1_sl_w1/script.py` (lines 934–945):
  Row  1: A21.2(0, 2)               => r{1} + r{1,3,6} - 2 r(V) <= -2
  Row  2: A21.2(0, 5)               => r{6} + r{1,4,6} - 2 r(V) <= -2
  Row  3: A21.2(3, 5)               => r{4} + r{2,4,6} - 2 r(V) <= -2
  Row  4: submod({1,6}, {2,6})      => r{1,2,6} + r{6} - r{1,6} - r{2,6} <= 0
  Row  5: submod({1,3,6}, {1,4,6})  => r{1,3,4,6} + r{1,6} - r{1,3,6} - r{1,4,6} <= 0
  Row  6: submod({2,4,6}, {2,5,6})  => r{2,4,5,6} + r{2,6} - r{2,4,6} - r{2,5,6} <= 0
  Row  7: mono({1,2}, {1,2,6})      => r{1,2} - r{1,2,6} <= 0
  Row  8: mono({3,4}, {1,3,4})      => r{3,4} - r{1,3,4} <= 0
  Row  9: mono({1,3,4}, {1,3,4,6})  => r{1,3,4} - r{1,3,4,6} <= 0
  Row 10: mono({2,5,6}, {2,4,5,6})  => r{2,5,6} - r{2,4,5,6} <= 0
-/
def cert10 : List CertRowKind := [
  .a21_2 ⟨0, by omega⟩ ⟨2, by omega⟩,
  .a21_2 ⟨0, by omega⟩ ⟨5, by omega⟩,
  .a21_2 ⟨3, by omega⟩ ⟨5, by omega⟩,
  .submod 66 68,       -- {1,6}, {2,6}
  .submod 74 82,       -- {1,3,6}, {1,4,6}
  .submod 84 100,      -- {2,4,6}, {2,5,6}
  .mono 6 70,          -- {1,2} ⊆ {1,2,6}
  .mono 24 26,         -- {3,4} ⊆ {1,3,4}
  .mono 26 90,         -- {1,3,4} ⊆ {1,3,4,6}
  .mono 100 116        -- {2,5,6} ⊆ {2,4,5,6}
]

theorem cert10_length : cert10.length = 10 := rfl

namespace CertRowKind

def lhsMasks : CertRowKind → List Nat
  | .a21_2 u v =>
    let nu := toMask (nonNbr u)
    let nv := toMask (nonNbr v)
    [nu &&& nv, nu ||| nv]
  | .submod A B => [A ||| B, A &&& B]
  | .mono S _ => [S]

def rhsMasks : CertRowKind → List Nat
  | .a21_2 _ _ => [127, 127]
  | .submod A B => [A, B]
  | .mono _ T => [T]

/-- Positive constant on LHS (so `lhsConst = 2` encodes RHS `-2`). -/
def lhsConst : CertRowKind → Nat
  | .a21_2 _ _ => 2
  | .submod _ _ => 0
  | .mono _ _ => 0

def valid : CertRowKind → Bool
  | .a21_2 _ _ => true
  | .submod A B => (A < 128) && (B < 128)
  | .mono S T => (S < 128) && (T < 128) && maskSub S T

end CertRowKind

/-- Check exact row-by-row correspondence with `p1_sl_w1/script.py` lines 934–945. -/
theorem cert10_exact_rows_match_p1_sl_w1 :
    cert10.map (fun r => (r.lhsMasks, r.rhsMasks, r.lhsConst)) = [
      ([2, 74],   [127, 127], 2),   -- A21.2(0,2): {1}, {1,3,6} vs 2*V, rhs -2
      ([64, 82],  [127, 127], 2),   -- A21.2(0,5): {6}, {1,4,6} vs 2*V, rhs -2
      ([16, 84],  [127, 127], 2),   -- A21.2(3,5): {4}, {2,4,6} vs 2*V, rhs -2
      ([70, 64],  [66, 68],   0),   -- submod({6},1,2): {1,2,6}, {6} vs {1,6}, {2,6}
      ([90, 66],  [74, 82],   0),   -- submod({1,6},3,4): {1,3,4,6}, {1,6} vs {1,3,6}, {1,4,6}
      ([116, 68], [84, 100],  0),   -- submod({2,6},4,5): {2,4,5,6}, {2,6} vs {2,4,6}, {2,5,6}
      ([6],       [70],       0),   -- mono: {1,2} ⊆ {1,2,6}
      ([24],      [26],       0),   -- mono: {3,4} ⊆ {1,3,4}
      ([26],      [90],       0),   -- mono: {1,3,4} ⊆ {1,3,4,6}
      ([100],     [116],      0)    -- mono: {2,5,6} ⊆ {2,4,5,6}
    ] := by decide

def sumMasks {M : Type u} [OrdAddCommMonoid M] (f : Subset → M) : List Nat → M
  | [] => 0
  | m :: ms => f (toSubset m) + sumMasks f ms

theorem sumMasks_append {M : Type u} [OrdAddCommMonoid M] (f : Subset → M) (xs ys : List Nat) :
    sumMasks f (xs ++ ys) = sumMasks f xs + sumMasks f ys := by
  induction xs with
  | nil => simp [sumMasks, OrdAddCommMonoid.zero_add]
  | cons x xs ih => simp [sumMasks, ih, OrdAddCommMonoid.add_assoc]

def allLhsMasks (cert : List CertRowKind) : List Nat := cert.flatMap CertRowKind.lhsMasks
def allRhsMasks (cert : List CertRowKind) : List Nat := cert.flatMap CertRowKind.rhsMasks
def totalLhsConst (cert : List CertRowKind) : Nat :=
  cert.foldl (fun acc r => acc + r.lhsConst) 0

def countMask (L : List Nat) (m : Nat) : Nat :=
  L.foldl (fun acc x => if x == m then acc + 1 else acc) 0

theorem countMask_foldl_shift (L : List Nat) (m init : Nat) :
    L.foldl (fun acc x => if x == m then acc + 1 else acc) init = init + countMask L m := by
  unfold countMask
  induction L generalizing init with
  | nil => simp
  | cons x xs ih =>
    simp only [List.foldl_cons]
    by_cases hx : x = m
    · subst hx
      simp only [beq_self_eq_true, ↓reduceIte]
      rw [ih (init + 1), ih 1]; omega
    · have : (x == m) = false := beq_false_of_ne hx
      simp only [this, Bool.false_eq_true, ↓reduceIte]
      exact ih init

theorem countMask_nil (m : Nat) : countMask [] m = 0 := rfl

theorem countMask_cons (x : Nat) (xs : List Nat) (m : Nat) :
    countMask (x :: xs) m = (if x == m then 1 else 0) + countMask xs m := by
  unfold countMask
  simp only [List.foldl_cons]
  rw [countMask_foldl_shift]
  by_cases hx : x = m
  · subst hx; simp [countMask]
  · have : (x == m) = false := beq_false_of_ne hx
    simp [this, countMask]

theorem sumNat_countMask_eq_sumMasks {M : Type u} [OrdAddCommMonoid M]
    (f : Subset → M) (L : List Nat) (hbound : ∀ m ∈ L, m < 128) :
    OrdAddCommMonoid.sumNat (fun m => OrdAddCommMonoid.nsmul (countMask L m) (f (toSubset m))) 128 =
      sumMasks f L := by
  induction L with
  | nil =>
    simp only [countMask_nil, OrdAddCommMonoid.nsmul_zero, sumMasks]
    exact OrdAddCommMonoid.sumNat_zero_fn 128
  | cons x xs ih =>
    have hx : x < 128 := hbound x (List.mem_cons_self)
    have hxs : ∀ m ∈ xs, m < 128 := fun m hm => hbound m (List.mem_cons_of_mem x hm)
    have hstep :
        OrdAddCommMonoid.sumNat
          (fun m => OrdAddCommMonoid.nsmul (countMask (x :: xs) m) (f (toSubset m))) 128 =
        OrdAddCommMonoid.sumNat
          (fun m => OrdAddCommMonoid.nsmul (if x == m then 1 else 0) (f (toSubset m)) +
                    OrdAddCommMonoid.nsmul (countMask xs m) (f (toSubset m))) 128 := by
      apply OrdAddCommMonoid.sumNat_congr; intro m _
      rw [countMask_cons, OrdAddCommMonoid.nsmul_add_left]
    rw [hstep, OrdAddCommMonoid.sumNat_add, ih hxs]
    have hsingle :
        OrdAddCommMonoid.sumNat
          (fun m => OrdAddCommMonoid.nsmul (if x == m then 1 else 0) (f (toSubset m))) 128 =
        f (toSubset x) := by
      have hc :
          OrdAddCommMonoid.sumNat
            (fun m => OrdAddCommMonoid.nsmul (if x == m then 1 else 0) (f (toSubset m))) 128 =
          OrdAddCommMonoid.sumNat
            (fun m => if m = x then f (toSubset m) else 0) 128 := by
        apply OrdAddCommMonoid.sumNat_congr; intro m _
        by_cases hmx : m = x
        · subst hmx; simp [OrdAddCommMonoid.nsmul_one]
        · have : (x == m) = false := beq_false_of_ne (fun h => hmx h.symm)
          simp [hmx, this, OrdAddCommMonoid.nsmul_zero]
      rw [hc]
      exact OrdAddCommMonoid.sumNat_single 128 x hx (fun m => f (toSubset m))
    rw [hsingle]; rfl

/-- Boolean verifier for a rational submodular Haemers certificate on `Cbar_7`:
    - every row is valid (`a21_2`, `submod`, or `mono` with `S ⊆ T`),
    - all masks lie in `0..127`,
    - for every `m < 127`, net count is non-negative (`countR ≤ countL`), and if
      strictly positive then `m` is an independent set of `Cbar_7`,
    - `countL 127 ≤ countR 127`, with `kV = countR 127 - countL 127`,
    - weighted independent-set count sum equals `cIndep`, and `totalLhsConst = Lc`. -/
def checkCertNat (cert : List CertRowKind) (kV cIndep Lc : Nat) : Bool :=
  let L := allLhsMasks cert
  let R := allRhsMasks cert
  cert.all CertRowKind.valid &&
  L.all (fun m => m < 128) &&
  R.all (fun m => m < 128) &&
  (List.range 127).all (fun m =>
    let cl := countMask L m
    let cr := countMask R m
    (cr <= cl) && ((cl == cr) || isIndepMask m)) &&
  (countMask L 127 <= countMask R 127) &&
  (countMask R 127 - countMask L 127 == kV) &&
  ((List.range 127).foldl (fun acc m =>
      acc + (countMask L m - countMask R m) * popcount m) 0 == cIndep) &&
  (totalLhsConst cert == Lc)

theorem cert10_allLhs :
    allLhsMasks cert10 = [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] := by
  decide

theorem cert10_allRhs :
    allRhsMasks cert10 = [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] := by
  decide

theorem countMask_eq_zero_of_not_mem (L : List Nat) (m : Nat) (h : m ∉ L) :
    countMask L m = 0 := by
  induction L with
  | nil => rfl
  | cons x xs ih =>
    rw [countMask_cons]
    have hx : x ≠ m := fun heq => h (by subst heq; exact List.mem_cons_self)
    have hxs : m ∉ xs := fun hm => h (List.mem_cons_of_mem x hm)
    simp [beq_false_of_ne hx, ih hxs]

/-- Kernel-verified exact balance of `cert10`: `kV = 6`, `cIndep = 8`, `Lc = 6`,
    i.e., `-6 * r(V) + 8 <= -6`, equivalently `14 * one <= 6 * r(V)`. -/
theorem cert10_valid_and_balanced : checkCertNat cert10 6 8 6 = true := by
  unfold checkCertNat
  simp only [Bool.and_eq_true]
  refine ⟨⟨⟨⟨⟨⟨⟨?_, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
  · decide
  · rw [cert10_allLhs]; decide
  · rw [cert10_allRhs]; decide
  · rw [cert10_allLhs, cert10_allRhs]
    apply List.all_eq_true.mpr; intro m hm
    by_cases hmem : m ∈ [2, 74, 64, 82, 16, 84, 70, 90, 66, 116, 68, 6, 24, 26, 100]
    · have hok : ([2, 74, 64, 82, 16, 84, 70, 90, 66, 116, 68, 6, 24, 26, 100]).all (fun x =>
          let cl := countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] x
          let cr := countMask [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] x
          (cr <= cl) && ((cl == cr) || isIndepMask x)) = true := by decide
      exact List.all_eq_true.mp hok m hmem
    · have hL : countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] m = 0 :=
        countMask_eq_zero_of_not_mem _ m (fun h => by
          simp only [List.mem_cons, List.not_mem_nil, or_false] at h
          rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
            (apply hmem; decide))
      have hne127 : m ≠ 127 := by
        have := List.mem_range.mp hm; omega
      have hR : countMask [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] m = 0 :=
        countMask_eq_zero_of_not_mem _ m (fun h => by
          simp only [List.mem_cons, List.not_mem_nil, or_false] at h
          rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
            first | exact hne127 rfl | (apply hmem; decide))
      simp [hL, hR]
  · rw [cert10_allLhs, cert10_allRhs]; decide
  · rw [cert10_allLhs, cert10_allRhs]; decide
  · rw [cert10_allLhs, cert10_allRhs]
    have hstep : ∀ (xs : List Nat) (acc : Nat),
        xs.foldl (fun a m => a + (countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] m -
                                  countMask [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] m) * popcount m) acc =
        (xs.filter (fun m => decide (m ∈ [2, 6, 16, 24, 64]))).foldl (fun a m => a + (countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] m -
                                  countMask [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] m) * popcount m) acc := by
      intro xs acc
      induction xs generalizing acc with
      | nil => rfl
      | cons x xs ih =>
        simp only [List.foldl_cons, List.filter_cons]
        by_cases hx : x ∈ [2, 6, 16, 24, 64]
        · have hdt : decide (x ∈ [2, 6, 16, 24, 64]) = true := decide_eq_true hx
          rw [hdt]; exact ih _
        · have hdf : decide (x ∈ [2, 6, 16, 24, 64]) = false := decide_eq_false hx
          rw [hdf]
          have hd : countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] x -
                    countMask [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] x = 0 := by
            by_cases h1 : x ∈ [66, 68, 70, 74, 82, 84, 90, 100, 116, 26, 127]
            · have hchk : [66, 68, 70, 74, 82, 84, 90, 100, 116, 26, 127].all (fun y =>
                countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] y -
                countMask [127, 127, 127, 127, 127, 127, 66, 68, 74, 82, 84, 100, 70, 26, 90, 116] y == 0) = true := by decide
              exact eq_of_beq (List.all_eq_true.mp hchk x h1)
            · have hL : countMask [2, 74, 64, 82, 16, 84, 70, 64, 90, 66, 116, 68, 6, 24, 26, 100] x = 0 :=
                countMask_eq_zero_of_not_mem _ x (fun h => by
                  simp only [List.mem_cons, List.not_mem_nil, or_false] at h
                  rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
                    first | (apply hx; decide) | (apply h1; decide))
              simp [hL]
          rw [hd, Nat.zero_mul, Nat.add_zero]
          exact ih acc
    rw [hstep]
    have hflt : (List.range 127).filter (fun m => decide (m ∈ [2, 6, 16, 24, 64])) = [2, 6, 16, 24, 64] := by
      decide
    rw [hflt]; decide
  · decide

/-- Signed integer balance of `cert10` explicitly showing every nonzero coefficient. -/
theorem cert10_nonzero_signed_coeffs :
    (List.range 128).filterMap (fun m =>
      let c : Int := (countMask (allLhsMasks cert10) m : Int) - (countMask (allRhsMasks cert10) m : Int)
      if c == 0 then none else some (m, c)) =
    [(2, 1), (6, 1), (16, 1), (24, 1), (64, 2), (127, -6)] := by
  decide

/-- Verify row-level soundness of each `CertRowKind`. -/
theorem row_sound {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) (r : CertRowKind) (hv : r.valid = true) :
    sumMasks f r.lhsMasks + OrdAddCommMonoid.nsmul r.lhsConst one ≤
      sumMasks f r.rhsMasks := by
  cases r with
  | a21_2 u v =>
    simp only [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
               OrdAddCommMonoid.add_zero]
    rw [toSubset_and, toSubset_or, toSubset_toMask, toSubset_toMask, toSubset_127]
    have h := hf.a21_2_universal u v
    rw [OrdAddCommMonoid.nsmul_two (f Subset.univ)] at h
    exact h
  | submod A B =>
    simp only [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
               OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    rw [toSubset_or, toSubset_and]
    exact hf.submod (toSubset A) (toSubset B)
  | mono S T =>
    simp only [CertRowKind.valid, Bool.and_eq_true] at hv
    simp only [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
               OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    exact hf.mono (toSubset_sub_of_maskSub hv.2)

theorem foldl_add_shift (cert : List CertRowKind) (init : Nat) :
    cert.foldl (fun acc r => acc + r.lhsConst) init = init + totalLhsConst cert := by
  unfold totalLhsConst
  induction cert generalizing init with
  | nil => simp
  | cons r rs ih =>
    simp only [List.foldl_cons, Nat.zero_add]
    rw [ih (init + r.lhsConst), ih r.lhsConst]; omega

theorem cert_sum_ineq {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) (cert : List CertRowKind)
    (hv : cert.all CertRowKind.valid = true) :
    sumMasks f (allLhsMasks cert) + OrdAddCommMonoid.nsmul (totalLhsConst cert) one ≤
      sumMasks f (allRhsMasks cert) := by
  induction cert with
  | nil =>
    simp [allLhsMasks, allRhsMasks, totalLhsConst, sumMasks,
          OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    exact OrdAddCommMonoid.le_refl 0
  | cons r rs ih =>
    simp only [List.all_cons, Bool.and_eq_true] at hv
    have hr := row_sound hf r hv.1
    have hrs := ih hv.2
    have hlhs : allLhsMasks (r :: rs) = r.lhsMasks ++ allLhsMasks rs := rfl
    have hrhs : allRhsMasks (r :: rs) = r.rhsMasks ++ allRhsMasks rs := rfl
    have hconst : totalLhsConst (r :: rs) = r.lhsConst + totalLhsConst rs := by
      unfold totalLhsConst; simp only [List.foldl_cons, Nat.zero_add]
      exact foldl_add_shift rs r.lhsConst
    rw [hlhs, hrhs, hconst, sumMasks_append, sumMasks_append, OrdAddCommMonoid.nsmul_add_left]
    have hre :
        (sumMasks f r.lhsMasks + sumMasks f (allLhsMasks rs)) +
        (OrdAddCommMonoid.nsmul r.lhsConst one + OrdAddCommMonoid.nsmul (totalLhsConst rs) one) =
        (sumMasks f r.lhsMasks + OrdAddCommMonoid.nsmul r.lhsConst one) +
        (sumMasks f (allLhsMasks rs) + OrdAddCommMonoid.nsmul (totalLhsConst rs) one) := by
      rw [OrdAddCommMonoid.add_assoc (sumMasks f r.lhsMasks) (sumMasks f (allLhsMasks rs)) _,
          ← OrdAddCommMonoid.add_assoc (sumMasks f (allLhsMasks rs)) (OrdAddCommMonoid.nsmul r.lhsConst one) _,
          OrdAddCommMonoid.add_comm (sumMasks f (allLhsMasks rs)) (OrdAddCommMonoid.nsmul r.lhsConst one),
          OrdAddCommMonoid.add_assoc (OrdAddCommMonoid.nsmul r.lhsConst one) (sumMasks f (allLhsMasks rs)) _,
          ← OrdAddCommMonoid.add_assoc (sumMasks f r.lhsMasks) (OrdAddCommMonoid.nsmul r.lhsConst one) _]
    rw [hre]
    exact OrdAddCommMonoid.add_le_add hr hrs

theorem foldl_popcount_eq_sumNat (L R : List Nat) (n : Nat) :
    (List.range n).foldl (fun acc m => acc + (countMask L m - countMask R m) * popcount m) 0 =
      OrdAddCommMonoid.sumNat (fun m => (countMask L m - countMask R m) * popcount m) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.range_succ, List.foldl_append, List.foldl_cons, List.foldl_nil, ih]
    rfl

/-- **Generic Certificate Soundness Theorem** over every cancellative ordered additive
    commutative monoid (covering every field, skew field, rational, and `II_1` factor):
    Any certificate accepted by `checkCertNat cert kV cIndep Lc` proves
      `(cIndep + Lc) • one ≤ kV • f(V)`. -/
theorem cert_sound {M : Type u} [OrdAddCancelCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f)
    (cert : List CertRowKind) (kV cIndep Lc : Nat)
    (hchk : checkCertNat cert kV cIndep Lc = true) :
    OrdAddCommMonoid.nsmul (cIndep + Lc) one ≤ OrdAddCommMonoid.nsmul kV (f Subset.univ) := by
  unfold checkCertNat at hchk
  simp only [Bool.and_eq_true] at hchk
  obtain ⟨⟨⟨⟨⟨⟨⟨hval, hLlt⟩, hRlt⟩, hmid⟩, hVle⟩, hVeq⟩, hIndSum⟩, hLcEq⟩ := hchk
  let L := allLhsMasks cert
  let R := allRhsMasks cert
  have hLbound : ∀ m ∈ L, m < 128 := fun m hm => by
    have := List.all_eq_true.mp hLlt m hm; exact of_decide_eq_true this
  have hRbound : ∀ m ∈ R, m < 128 := fun m hm => by
    have := List.all_eq_true.mp hRlt m hm; exact of_decide_eq_true this
  have hsum := cert_sum_ineq hf cert hval
  have hLc : totalLhsConst cert = Lc := eq_of_beq hLcEq
  rw [hLc] at hsum
  rw [← sumNat_countMask_eq_sumMasks f L hLbound,
      ← sumNat_countMask_eq_sumMasks f R hRbound] at hsum
  -- Split counts into shared part `min (cl m) (cr m)` + excess part
  let shared : Nat → M := fun m => OrdAddCommMonoid.nsmul (min (countMask L m) (countMask R m)) (f (toSubset m))
  let exL : Nat → M := fun m => OrdAddCommMonoid.nsmul (countMask L m - countMask R m) (f (toSubset m))
  let exR : Nat → M := fun m => OrdAddCommMonoid.nsmul (countMask R m - countMask L m) (f (toSubset m))
  have hsplitL : OrdAddCommMonoid.sumNat (fun m => OrdAddCommMonoid.nsmul (countMask L m) (f (toSubset m))) 128 =
      OrdAddCommMonoid.sumNat shared 128 + OrdAddCommMonoid.sumNat exL 128 := by
    rw [← OrdAddCommMonoid.sumNat_add]
    apply OrdAddCommMonoid.sumNat_congr; intro m _
    rw [← OrdAddCommMonoid.nsmul_add_left]
    congr 1; omega
  have hsplitR : OrdAddCommMonoid.sumNat (fun m => OrdAddCommMonoid.nsmul (countMask R m) (f (toSubset m))) 128 =
      OrdAddCommMonoid.sumNat shared 128 + OrdAddCommMonoid.sumNat exR 128 := by
    rw [← OrdAddCommMonoid.sumNat_add]
    apply OrdAddCommMonoid.sumNat_congr; intro m _
    rw [← OrdAddCommMonoid.nsmul_add_left]
    congr 1; omega
  rw [hsplitL, hsplitR, OrdAddCommMonoid.add_assoc] at hsum
  have hcancel : OrdAddCommMonoid.sumNat exL 128 + OrdAddCommMonoid.nsmul Lc one ≤
      OrdAddCommMonoid.sumNat exR 128 :=
    OrdAddCancelCommMonoid.le_of_add_le_add_left hsum
  -- Simplify exL: term m=127 is 0, terms m<127 are independent-set cardinalities
  have hVle' : countMask L 127 ≤ countMask R 127 := of_decide_eq_true hVle
  have hVeq' : countMask R 127 - countMask L 127 = kV := eq_of_beq hVeq
  have hexL_eq : OrdAddCommMonoid.sumNat exL 128 = OrdAddCommMonoid.nsmul cIndep one := by
    have hsplit128 : OrdAddCommMonoid.sumNat exL 128 = OrdAddCommMonoid.sumNat exL 127 + exL 127 := rfl
    rw [hsplit128]
    have h127 : exL 127 = 0 := by
      simp only [exL, show countMask L 127 - countMask R 127 = 0 by omega,
                 OrdAddCommMonoid.nsmul_zero]
    rw [h127, OrdAddCommMonoid.add_zero]
    have hsub : OrdAddCommMonoid.sumNat exL 127 =
        OrdAddCommMonoid.sumNat (fun m => OrdAddCommMonoid.nsmul ((countMask L m - countMask R m) * popcount m) one) 127 := by
      apply OrdAddCommMonoid.sumNat_congr; intro m hm
      have hm_all := List.all_eq_true.mp hmid m (List.mem_range.mpr hm)
      simp only [Bool.and_eq_true, Bool.or_eq_true] at hm_all
      by_cases heq : countMask L m = countMask R m
      · simp [exL, heq, OrdAddCommMonoid.nsmul_zero]
      · have hne : (countMask L m == countMask R m) = false := beq_false_of_ne heq
        have hind_b : isIndepMask m = true := by
          cases hm_all.2 with
          | inl h => rw [hne] at h; cases h
          | inr h => exact h
        have hind := isIndep_of_isIndepMask hind_b
        simp only [exL]
        rw [hf.indep_eq (toSubset m) hind, card_toSubset_eq_popcount,
            ← OrdAddCommMonoid.nsmul_mul]
    rw [hsub]
    have hpull : ∀ n, OrdAddCommMonoid.sumNat (fun m => OrdAddCommMonoid.nsmul ((countMask L m - countMask R m) * popcount m) one) n =
        OrdAddCommMonoid.nsmul (OrdAddCommMonoid.sumNat (fun m => (countMask L m - countMask R m) * popcount m) n) one := by
      intro n; induction n with
      | zero => rfl
      | succ n ih =>
        simp only [OrdAddCommMonoid.sumNat, ih]
        rw [OrdAddCommMonoid.nsmul_add_left]
    rw [hpull 127, ← foldl_popcount_eq_sumNat, eq_of_beq hIndSum]
  -- Simplify exR: all terms m<127 are 0, term m=127 is kV • f(univ)
  have hexR_eq : OrdAddCommMonoid.sumNat exR 128 = OrdAddCommMonoid.nsmul kV (f Subset.univ) := by
    have hsplit128 : OrdAddCommMonoid.sumNat exR 128 = OrdAddCommMonoid.sumNat exR 127 + exR 127 := rfl
    rw [hsplit128]
    have hzero : OrdAddCommMonoid.sumNat exR 127 = 0 := by
      have : OrdAddCommMonoid.sumNat exR 127 = OrdAddCommMonoid.sumNat (fun _ => 0) 127 := by
        apply OrdAddCommMonoid.sumNat_congr; intro m hm
        have hm_all := List.all_eq_true.mp hmid m (List.mem_range.mpr hm)
        simp only [Bool.and_eq_true] at hm_all
        have hle : countMask R m ≤ countMask L m := of_decide_eq_true hm_all.1
        simp only [exR, show countMask R m - countMask L m = 0 by omega,
                   OrdAddCommMonoid.nsmul_zero]
      rw [this, OrdAddCommMonoid.sumNat_zero_fn]
    rw [hzero, OrdAddCommMonoid.zero_add]
    simp only [exR, hVeq', toSubset_127]
  rw [hexL_eq, hexR_eq, ← OrdAddCommMonoid.nsmul_add_left] at hcancel
  exact hcancel

/--
  **Main Universal Theorem (`cbar7_haemers_cert10_gen`):**
  For every cancellative ordered additive commutative monoid `(M, +, 0, ≤)` with unit `one`
  and every submodular Haemers rank function `f` on `Cbar_7`,
  the exact 10-row certificate `cert10` proves:
    `14 • one ≤ 6 • f(V)`   (i.e., `-6 * r(V) + 8 ≤ -6`, `r(V) ≥ 7/3`).
-/
theorem cbar7_haemers_cert10_gen {M : Type u} [OrdAddCancelCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    OrdAddCommMonoid.nsmul 14 one ≤ OrdAddCommMonoid.nsmul 6 (f Subset.univ) :=
  cert_sound hf cert10 6 8 6 cert10_valid_and_balanced

/-! ### Explicit Individual Row Lemmas (1–10) & Manual Combination -/

theorem row1_a21_0_2 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    f (toSubset 2) + f (toSubset 74) + OrdAddCommMonoid.nsmul 2 one ≤
      f Subset.univ + f Subset.univ := by
  have h := row_sound hf (.a21_2 ⟨0, by omega⟩ ⟨2, by omega⟩) rfl
  simp only [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
             OrdAddCommMonoid.add_zero, toSubset_127,
             show toMask (nonNbr ⟨0, by omega⟩) &&& toMask (nonNbr ⟨2, by omega⟩) = 2 by decide,
             show toMask (nonNbr ⟨0, by omega⟩) ||| toMask (nonNbr ⟨2, by omega⟩) = 74 by decide] at h
  exact h

theorem row2_a21_0_5 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    f (toSubset 64) + f (toSubset 82) + OrdAddCommMonoid.nsmul 2 one ≤
      f Subset.univ + f Subset.univ := by
  have h := row_sound hf (.a21_2 ⟨0, by omega⟩ ⟨5, by omega⟩) rfl
  simp only [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
             OrdAddCommMonoid.add_zero, toSubset_127,
             show toMask (nonNbr ⟨0, by omega⟩) &&& toMask (nonNbr ⟨5, by omega⟩) = 64 by decide,
             show toMask (nonNbr ⟨0, by omega⟩) ||| toMask (nonNbr ⟨5, by omega⟩) = 82 by decide] at h
  exact h

theorem row3_a21_3_5 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    f (toSubset 16) + f (toSubset 84) + OrdAddCommMonoid.nsmul 2 one ≤
      f Subset.univ + f Subset.univ := by
  have h := row_sound hf (.a21_2 ⟨3, by omega⟩ ⟨5, by omega⟩) rfl
  simp only [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
             OrdAddCommMonoid.add_zero, toSubset_127,
             show toMask (nonNbr ⟨3, by omega⟩) &&& toMask (nonNbr ⟨5, by omega⟩) = 16 by decide,
             show toMask (nonNbr ⟨3, by omega⟩) ||| toMask (nonNbr ⟨5, by omega⟩) = 84 by decide] at h
  exact h

theorem row4_submod_6_1_2 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    f (toSubset 70) + f (toSubset 64) ≤ f (toSubset 66) + f (toSubset 68) := by
  simpa [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
         OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    using row_sound hf (.submod 66 68) (by decide)

theorem row5_submod_16_3_4 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    f (toSubset 90) + f (toSubset 66) ≤ f (toSubset 74) + f (toSubset 82) := by
  simpa [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
         OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    using row_sound hf (.submod 74 82) (by decide)

theorem row6_submod_26_4_5 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    f (toSubset 116) + f (toSubset 68) ≤ f (toSubset 84) + f (toSubset 100) := by
  simpa [CertRowKind.lhsMasks, CertRowKind.rhsMasks, CertRowKind.lhsConst, sumMasks,
         OrdAddCommMonoid.nsmul_zero, OrdAddCommMonoid.add_zero]
    using row_sound hf (.submod 84 100) (by decide)

theorem row7_mono_12 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) : f (toSubset 6) ≤ f (toSubset 70) :=
  hf.mono (toSubset_sub_of_maskSub (by decide))

theorem row8_mono_34 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) : f (toSubset 24) ≤ f (toSubset 26) :=
  hf.mono (toSubset_sub_of_maskSub (by decide))

theorem row9_mono_134 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) : f (toSubset 26) ≤ f (toSubset 90) :=
  hf.mono (toSubset_sub_of_maskSub (by decide))

theorem row10_mono_256 {M : Type u} [OrdAddCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) : f (toSubset 100) ≤ f (toSubset 116) :=
  hf.mono (toSubset_sub_of_maskSub (by decide))

/-! ## Section 5: Scaled `Nat`, Signed `Int`, `QRat`, and Lovász-Separation Corollaries -/

structure SubmodHaemersRank (d : Nat) (f : Subset → Nat) : Prop where
  le_card : ∀ S, f S ≤ Subset.card S * d
  mono : ∀ {S T}, Subset.sub S T → f S ≤ f T
  submod : ∀ S T, f (Subset.union S T) + f (Subset.inter S T) ≤ f S + f T
  empty_eq : f Subset.empty = 0
  nonadj_add : ∀ v S, nonAdjTo v S → f (Subset.insert v S) = f S + d

theorem SubmodHaemersRank.toGen {d : Nat} {f : Subset → Nat}
    (hf : SubmodHaemersRank d f) : SubmodHaemersAxioms Nat d f where
  nonneg := fun _ => Nat.zero_le _
  le_card := fun S => by rw [nat_nsmul_eq]; exact hf.le_card S
  mono := hf.mono
  submod := hf.submod
  empty_eq := hf.empty_eq
  nonadj_add := hf.nonadj_add

/-- Exact 10-row bound over `Nat`: `14 * d ≤ 6 * f(V)`. -/
theorem cbar7_haemers_cert10_scaled {d : Nat} {f : Subset → Nat}
    (hf : SubmodHaemersRank d f) : 14 * d ≤ 6 * f Subset.univ := by
  have h := cbar7_haemers_cert10_gen hf.toGen
  rw [nat_nsmul_eq, nat_nsmul_eq] at h
  exact h

/-- Reduced exact bound over `Nat`: `7 * d ≤ 3 * f(V)` (i.e. `f(V)/d ≥ 7/3`). -/
theorem cbar7_haemers_ge_7_3_scaled {d : Nat} {f : Subset → Nat}
    (hf : SubmodHaemersRank d f) : 7 * d ≤ 3 * f Subset.univ := by
  have h := cbar7_haemers_cert10_scaled hf; omega

/-- Exact signed certificate inequality in `Int`: `-6 * f(V) + 8 * d ≤ -6 * d`. -/
theorem cbar7_cert10_signed_int {d : Nat} {f : Subset → Nat}
    (hf : SubmodHaemersRank d f) :
    (-6 : Int) * (f Subset.univ : Int) + 8 * (d : Int) ≤ (-6 : Int) * (d : Int) := by
  have h := cbar7_haemers_cert10_scaled hf
  omega

/-- Direct deduction from the signed inequality: `-6 r(V) + 8 ≤ -6 => r(V) ≥ 7/3`. -/
theorem cbar7_cert10_signed_int_implies {d : Nat} {rV : Int}
    (h : (-6 : Int) * rV + 8 * (d : Int) ≤ (-6 : Int) * (d : Int)) :
    (7 : Int) * (d : Int) ≤ 3 * rV := by
  omega

/-- Unscaled (`d = 1`) integer Haemers rank on `Cbar_7`: `f(V) ≥ 3`. -/
theorem cbar7_haemers_unit_ge_3 {f : Subset → Nat}
    (hf : SubmodHaemersRank 1 f) : 3 ≤ f Subset.univ := by
  have h := cbar7_haemers_ge_7_3_scaled hf; omega

/-! ### Self-contained non-negative rationals `QRat` -/

structure QNN where
  num : Nat
  den : Nat
  den_pos : 0 < den

namespace QNN

def zero : QNN := ⟨0, 1, by omega⟩
def one : QNN := ⟨1, 1, by omega⟩
def add (a b : QNN) : QNN :=
  ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩
def le (a b : QNN) : Prop := a.num * b.den ≤ b.num * a.den
def eqv (a b : QNN) : Prop := a.num * b.den = b.num * a.den

theorem eqv_refl (a : QNN) : eqv a a := rfl
theorem eqv_symm {a b : QNN} (h : eqv a b) : eqv b a := h.symm
theorem eqv_trans {a b c : QNN} (hab : eqv a b) (hbc : eqv b c) : eqv a c := by
  unfold eqv at *
  have h1 : a.num * c.den * b.den = b.num * c.den * a.den := by
    calc a.num * c.den * b.den = (a.num * b.den) * c.den := by
            rw [Nat.mul_right_comm]
      _ = (b.num * a.den) * c.den := by rw [hab]
      _ = b.num * c.den * a.den := by rw [Nat.mul_right_comm]
  have h2 : c.num * a.den * b.den = b.num * c.den * a.den := by
    calc c.num * a.den * b.den = (c.num * b.den) * a.den := by
            rw [Nat.mul_right_comm]
      _ = (b.num * c.den) * a.den := by rw [← hbc]
  exact Nat.eq_of_mul_eq_mul_right b.den_pos (h1.trans h2.symm)

theorem le_refl (a : QNN) : le a a := Nat.le_refl _

theorem le_trans {a b c : QNN} (hab : le a b) (hbc : le b c) : le a c := by
  unfold le at *
  have h1 : a.num * c.den * b.den ≤ b.num * c.den * a.den := by
    calc a.num * c.den * b.den = (a.num * b.den) * c.den := by rw [Nat.mul_right_comm]
      _ ≤ (b.num * a.den) * c.den := Nat.mul_le_mul_right _ hab
      _ = b.num * c.den * a.den := by rw [Nat.mul_right_comm]
  have h2 : b.num * c.den * a.den ≤ c.num * a.den * b.den := by
    calc b.num * c.den * a.den = (b.num * c.den) * a.den := rfl
      _ ≤ (c.num * b.den) * a.den := Nat.mul_le_mul_right _ hbc
      _ = c.num * a.den * b.den := by rw [Nat.mul_right_comm]
  exact Nat.le_of_mul_le_mul_right (Nat.le_trans h1 h2) b.den_pos

theorem add_assoc (a b c : QNN) : eqv (add (add a b) c) (add a (add b c)) := by
  unfold eqv add; simp only
  have hl : (a.num * b.den + b.num * a.den) * c.den + c.num * (a.den * b.den) =
      a.num * (b.den * c.den) + (b.num * c.den + c.num * b.den) * a.den := by
    simp only [Nat.add_mul]
    ac_rfl
  have hr : a.den * b.den * c.den = a.den * (b.den * c.den) := Nat.mul_assoc _ _ _
  rw [hl, hr]

theorem add_comm (a b : QNN) : eqv (add a b) (add b a) := by
  unfold eqv add; simp only
  rw [Nat.add_comm (a.num * b.den) (b.num * a.den), Nat.mul_comm a.den b.den]

theorem zero_add (a : QNN) : eqv (add zero a) a := by
  unfold eqv add zero; simp only [Nat.zero_mul, Nat.zero_add, Nat.mul_one, Nat.one_mul]

theorem add_le_add {a b c d : QNN} (hab : le a b) (hcd : le c d) :
    le (add a c) (add b d) := by
  unfold le add at *; simp only
  have h1 : a.num * c.den * (b.den * d.den) ≤ b.num * d.den * (a.den * c.den) := by
    have hl : a.num * c.den * (b.den * d.den) = (a.num * b.den) * (c.den * d.den) := by
      ac_rfl
    have hr : b.num * d.den * (a.den * c.den) = (b.num * a.den) * (c.den * d.den) := by
      ac_rfl
    rw [hl, hr]; exact Nat.mul_le_mul_right _ hab
  have h2 : c.num * a.den * (b.den * d.den) ≤ d.num * b.den * (a.den * c.den) := by
    have hl : c.num * a.den * (b.den * d.den) = (c.num * d.den) * (a.den * b.den) := by
      ac_rfl
    have hr : d.num * b.den * (a.den * c.den) = (d.num * c.den) * (a.den * b.den) := by
      ac_rfl
    rw [hl, hr]; exact Nat.mul_le_mul_right _ hcd
  rw [Nat.add_mul, Nat.add_mul]
  exact Nat.add_le_add h1 h2

theorem le_of_add_le_add_left {a b c : QNN} (h : le (add a b) (add a c)) : le b c := by
  unfold le add at *; simp only at h
  have h1 : a.num * b.den * (a.den * c.den) = a.num * c.den * (a.den * b.den) := by ac_rfl
  rw [Nat.add_mul, Nat.add_mul, h1] at h
  have h2 := Nat.le_of_add_le_add_left h
  have h3 : b.num * a.den * (a.den * c.den) = (b.num * c.den) * (a.den * a.den) := by ac_rfl
  have h4 : c.num * a.den * (a.den * b.den) = (c.num * b.den) * (a.den * a.den) := by ac_rfl
  rw [h3, h4] at h2
  exact Nat.le_of_mul_le_mul_right h2 (Nat.mul_pos a.den_pos a.den_pos)

theorem add_congr {a a' b b' : QNN} (ha : eqv a a') (hb : eqv b b') :
    eqv (add a b) (add a' b') := by
  unfold eqv add at *; simp only
  have h1 : a.num * b.den * (a'.den * b'.den) = a'.num * b'.den * (a.den * b.den) := by
    calc a.num * b.den * (a'.den * b'.den)
        = (a.num * a'.den) * (b.den * b'.den) := by ac_rfl
      _ = (a'.num * a.den) * (b.den * b'.den) := by rw [ha]
      _ = a'.num * b'.den * (a.den * b.den) := by ac_rfl
  have h2 : b.num * a.den * (a'.den * b'.den) = b'.num * a'.den * (a.den * b.den) := by
    calc b.num * a.den * (a'.den * b'.den)
        = (b.num * b'.den) * (a.den * a'.den) := by ac_rfl
      _ = (b'.num * b.den) * (a.den * a'.den) := by rw [hb]
      _ = b'.num * a'.den * (a.den * b.den) := by ac_rfl
  rw [Nat.add_mul, Nat.add_mul, h1, h2]

theorem le_congr {a a' b b' : QNN} (ha : eqv a a') (hb : eqv b b') (h : le a b) :
    le a' b' := by
  apply le_trans (b := a)
  · unfold le; rw [eqv_symm ha]; exact Nat.le_refl _
  · apply le_trans h
    unfold le; rw [hb]; exact Nat.le_refl _

end QNN

def qnnSetoid : Setoid QNN where
  r := QNN.eqv
  iseqv := ⟨QNN.eqv_refl, QNN.eqv_symm, QNN.eqv_trans⟩

def QRat := Quotient qnnSetoid

namespace QRat

def mk (a : QNN) : QRat := Quotient.mk qnnSetoid a
def zero : QRat := mk QNN.zero
def one : QRat := mk QNN.one
def ofRat (num den : Nat) (h : 0 < den) : QRat := mk ⟨num, den, h⟩

def add : QRat → QRat → QRat :=
  Quotient.lift₂ (fun a b => mk (QNN.add a b)) (fun _ _ _ _ ha hb =>
    Quotient.sound (QNN.add_congr ha hb))

def le : QRat → QRat → Prop :=
  Quotient.lift₂ QNN.le (fun _ _ _ _ ha hb =>
    propext ⟨QNN.le_congr ha hb, QNN.le_congr (QNN.eqv_symm ha) (QNN.eqv_symm hb)⟩)

instance : OrdAddCancelCommMonoid QRat where
  add := add
  zero := zero
  le := le
  add_assoc := fun a b c =>
    Quotient.inductionOn₃ a b c fun x y z => Quotient.sound (QNN.add_assoc x y z)
  add_comm := fun a b =>
    Quotient.inductionOn₂ a b fun x y => Quotient.sound (QNN.add_comm x y)
  zero_add := fun a =>
    Quotient.inductionOn a fun x => Quotient.sound (QNN.zero_add x)
  le_refl := fun a => Quotient.inductionOn a fun x => QNN.le_refl x
  le_trans := fun {a b c} =>
    Quotient.inductionOn₃ a b c fun _ _ _ hab hbc => QNN.le_trans hab hbc
  add_le_add := fun {a b c d} =>
    Quotient.inductionOn₃ a b c (fun _ _ _ =>
      Quotient.inductionOn d fun _ hab hcd => QNN.add_le_add hab hcd)
  le_of_add_le_add_left := fun {a b c} =>
    Quotient.inductionOn₃ a b c fun _ _ _ h => QNN.le_of_add_le_add_left h

theorem nsmul_mk (k : Nat) (a : QNN) :
    OrdAddCommMonoid.nsmul k (mk a) = mk ⟨k * a.num, a.den, a.den_pos⟩ := by
  induction k with
  | zero =>
    apply Quotient.sound
    show QNN.eqv QNN.zero ⟨0 * a.num, a.den, a.den_pos⟩
    unfold QNN.eqv QNN.zero; simp
  | succ k ih =>
    rw [OrdAddCommMonoid.nsmul_succ, ih]
    apply Quotient.sound
    show QNN.eqv (QNN.add ⟨k * a.num, a.den, a.den_pos⟩ a) ⟨(k + 1) * a.num, a.den, a.den_pos⟩
    unfold QNN.eqv QNN.add; simp only
    have h1 : (k * a.num * a.den + a.num * a.den) * a.den =
        (k + 1) * a.num * (a.den * a.den) := by
      rw [Nat.succ_mul, Nat.add_mul, Nat.add_mul]
      ac_rfl
    exact h1

theorem le_mk_iff (a b : QNN) : mk a ≤ mk b ↔ a.num * b.den ≤ b.num * a.den :=
  Iff.rfl

theorem eq_mk_iff (a b : QNN) : mk a = mk b ↔ a.num * b.den = b.num * a.den :=
  ⟨Quotient.exact, fun h => Quotient.sound h⟩

end QRat

abbrev SubmodHaemersRankQ (f : Subset → QRat) : Prop :=
  SubmodHaemersAxioms QRat QRat.one f

/-- **Exact rational theorem over `QRat`:** every submodular Haemers rank function
    on `Cbar_7` satisfies `f(V) ≥ 7/3`. -/
theorem cbar7_haemers_ge_7_3_Q {f : Subset → QRat} (hf : SubmodHaemersRankQ f) :
    QRat.ofRat 7 3 (by omega) ≤ f Subset.univ := by
  have h := cbar7_haemers_cert10_gen hf
  have hl : OrdAddCommMonoid.nsmul 14 QRat.one = QRat.mk ⟨14, 1, by omega⟩ := by
    change OrdAddCommMonoid.nsmul 14 (QRat.mk QNN.one) = QRat.mk ⟨14, 1, by omega⟩
    rw [QRat.nsmul_mk]; rfl
  rw [hl] at h
  exact Quotient.inductionOn (f Subset.univ) (fun r h => by
    have hle : 14 * r.den ≤ 6 * r.num * 1 := by
      change QRat.mk ⟨14, 1, by omega⟩ ≤ OrdAddCommMonoid.nsmul 6 (QRat.mk r) at h
      rw [QRat.nsmul_mk] at h
      exact h
    show 7 * r.den ≤ r.num * 3
    omega) h

/-- Complement duality sanity check: `H_f^F(C_7) * H_f^F(Cbar_7) = (7/2)*(7/3) = 49/6 > 7`. -/
theorem complement_duality_slack_check : 7 * 7 > 7 * (2 * 3) := by decide

/-- Numerical separation above Lovász `ϑ(Cbar_7) = 1 + sec(π/7) ≈ 2.109916`: `7/3 > 211/100`. -/
theorem seven_thirds_gt_211_100 : 7 * 100 > 3 * 211 := by decide

/-- Algebraic separation: for `ρ = 2 cos(π/7)` (root of `P(x) = x^3 - x^2 - 2x + 1` in `(3/2, 2)`),
    `ρ > 3/2` directly implies `ϑ(Cbar_7) = 1 + 2/ρ < 7/3`. -/
theorem vartheta_cbar7_lt_seven_thirds_of_rho_gt_3_2 {ρ d : Int} (_hd : 0 < d) (hρ : 3 * d < 2 * ρ) :
    3 * (ρ + 2 * d) < 7 * ρ := by
  omega

/-- Sign change witnessing `ρ ∈ (3/2, 2)` for `P(x) = x^3 - x^2 - 2x + 1`:
    `8 * P(3/2) = 27 - 18 - 24 + 8 = -7 < 0` and `P(2) = 8 - 4 - 4 + 1 = 1 > 0`. -/
theorem minimal_poly_rho_bracket :
    (3 * 3 * 3 - 2 * (3 * 3) - 2 * (3 * 4) + 8 : Int) = -7 ∧
    (2 * 2 * 2 - 2 * 2 - 2 * 2 + 1 : Int) = 1 := by
  decide

/-! ### Explicit Manual 10-Row Combination (Matching `p1_sl_w1` Line-by-Line) -/

/-- Direct proof combining all 10 named row lemmas (`row1_a21_0_2` .. `row10_mono_256`)
    and cancelling the 10 matched interior terms to obtain `14 • one ≤ 6 • f(V)`. -/
theorem cbar7_cert10_manual_ineq {M : Type u} [OrdAddCancelCommMonoid M] {one : M} {f : Subset → M}
    (hf : SubmodHaemersAxioms M one f) :
    OrdAddCommMonoid.nsmul 14 one ≤ OrdAddCommMonoid.nsmul 6 (f Subset.univ) := by
  -- Row 1–3 (A21.2)
  have r1 := row1_a21_0_2 hf
  have r2 := row2_a21_0_5 hf
  have r3 := row3_a21_3_5 hf
  -- Row 4–6 (submodularity)
  have r4 := row4_submod_6_1_2 hf
  have r5 := row5_submod_16_3_4 hf
  have r6 := row6_submod_26_4_5 hf
  -- Row 7–10 (monotonicity)
  have r7 := row7_mono_12 hf
  have r8 := row8_mono_34 hf
  have r9 := row9_mono_134 hf
  have r10 := row10_mono_256 hf
  -- Independent-set values
  have h1 : f (toSubset 2) = one := by
    rw [show toSubset 2 = Subset.singleton ⟨1, by omega⟩ by apply Subset.ext; intro v; revert v; decide]
    exact hf.singleton_eq _
  have h6 : f (toSubset 64) = one := by
    rw [show toSubset 64 = Subset.singleton ⟨6, by omega⟩ by apply Subset.ext; intro v; revert v; decide]
    exact hf.singleton_eq _
  have h4 : f (toSubset 16) = one := by
    rw [show toSubset 16 = Subset.singleton ⟨4, by omega⟩ by apply Subset.ext; intro v; revert v; decide]
    exact hf.singleton_eq _
  have h12 : f (toSubset 6) = OrdAddCommMonoid.nsmul 2 one := by
    rw [hf.indep_eq _ (isIndep_of_isIndepMask (by decide)), card_toSubset_eq_popcount]
    rfl
  have h34 : f (toSubset 24) = OrdAddCommMonoid.nsmul 2 one := by
    rw [hf.indep_eq _ (isIndep_of_isIndepMask (by decide)), card_toSubset_eq_popcount]
    rfl
  -- Chain Rows 7+4: f{1,2} + f{6} ≤ f{1,6} + f{2,6}
  have c1 : f (toSubset 6) + f (toSubset 64) ≤ f (toSubset 66) + f (toSubset 68) :=
    OrdAddCommMonoid.le_trans (OrdAddCommMonoid.add_le_add_right _ r7) r4
  -- Chain Rows 8+9+5: f{3,4} + f{1,6} ≤ f{1,3,6} + f{1,4,6}
  have c2 : f (toSubset 24) + f (toSubset 66) ≤ f (toSubset 74) + f (toSubset 82) :=
    OrdAddCommMonoid.le_trans (OrdAddCommMonoid.add_le_add_right _ (OrdAddCommMonoid.le_trans r8 r9)) r5
  -- Chain Rows 10+6: f{2,6} ≤ f{2,4,6}
  have c3 : f (toSubset 68) ≤ f (toSubset 84) := by
    have htmp : f (toSubset 100) + f (toSubset 68) ≤ f (toSubset 84) + f (toSubset 100) :=
      OrdAddCommMonoid.le_trans (OrdAddCommMonoid.add_le_add_right _ r10) r6
    rw [OrdAddCommMonoid.add_comm (f (toSubset 84)) (f (toSubset 100))] at htmp
    exact OrdAddCancelCommMonoid.le_of_add_le_add_left htmp
  -- Combine c1 + c2 + c3 and cancel f{1,6}, f{2,6}
  have c12 : (f (toSubset 6) + f (toSubset 64)) + (f (toSubset 24) + f (toSubset 66)) ≤
      (f (toSubset 66) + f (toSubset 68)) + (f (toSubset 74) + f (toSubset 82)) :=
    OrdAddCommMonoid.add_le_add c1 c2
  have c12' : f (toSubset 66) + (f (toSubset 6) + f (toSubset 64) + f (toSubset 24)) ≤
      f (toSubset 66) + (f (toSubset 68) + f (toSubset 74) + f (toSubset 82)) := by
    have hl : (f (toSubset 6) + f (toSubset 64)) + (f (toSubset 24) + f (toSubset 66)) =
        f (toSubset 66) + (f (toSubset 6) + f (toSubset 64) + f (toSubset 24)) := by
      rw [OrdAddCommMonoid.add_comm (f (toSubset 24)) (f (toSubset 66)),
          ← OrdAddCommMonoid.add_assoc,
          OrdAddCommMonoid.add_comm (f (toSubset 6) + f (toSubset 64)) (f (toSubset 66)),
          OrdAddCommMonoid.add_assoc (f (toSubset 66)) (f (toSubset 6) + f (toSubset 64)) (f (toSubset 24))]
    have hr : (f (toSubset 66) + f (toSubset 68)) + (f (toSubset 74) + f (toSubset 82)) =
        f (toSubset 66) + (f (toSubset 68) + f (toSubset 74) + f (toSubset 82)) := by
      rw [OrdAddCommMonoid.add_assoc, OrdAddCommMonoid.add_assoc,
          ← OrdAddCommMonoid.add_assoc (f (toSubset 68))]
    rw [← hl, ← hr]; exact c12
  have c12c := OrdAddCancelCommMonoid.le_of_add_le_add_left c12'
  have c123 : f (toSubset 6) + f (toSubset 64) + f (toSubset 24) ≤
      f (toSubset 84) + f (toSubset 74) + f (toSubset 82) := by
    refine OrdAddCommMonoid.le_trans c12c ?_
    exact OrdAddCommMonoid.add_le_add_right _ (OrdAddCommMonoid.add_le_add_right _ c3)
  -- Add remaining terms from Rows 1–3 and cancel f{1,3,6}, f{1,4,6}, f{2,4,6}
  have r123 :
      (f (toSubset 2) + f (toSubset 74) + OrdAddCommMonoid.nsmul 2 one) +
      (f (toSubset 64) + f (toSubset 82) + OrdAddCommMonoid.nsmul 2 one) +
      (f (toSubset 16) + f (toSubset 84) + OrdAddCommMonoid.nsmul 2 one) ≤
      (f Subset.univ + f Subset.univ) + (f Subset.univ + f Subset.univ) +
      (f Subset.univ + f Subset.univ) :=
    OrdAddCommMonoid.add_le_add (OrdAddCommMonoid.add_le_add r1 r2) r3
  rw [h1, h6, h4] at r123
  rw [h12, h6, h34] at c123
  -- Substitute c123: 5 • one ≤ f{84} + f{74} + f{82}
  have h5 : OrdAddCommMonoid.nsmul 5 one ≤ f (toSubset 84) + (f (toSubset 74) + f (toSubset 82)) := by
    have hl : OrdAddCommMonoid.nsmul 2 one + one + OrdAddCommMonoid.nsmul 2 one =
        OrdAddCommMonoid.nsmul 5 one := by
      have : OrdAddCommMonoid.nsmul 2 one + one = OrdAddCommMonoid.nsmul 3 one := rfl
      rw [this, ← OrdAddCommMonoid.nsmul_add_left 3 2]
    rw [← hl, ← OrdAddCommMonoid.add_assoc]
    exact c123
  have hrhs : (f Subset.univ + f Subset.univ) + (f Subset.univ + f Subset.univ) +
      (f Subset.univ + f Subset.univ) = OrdAddCommMonoid.nsmul 6 (f Subset.univ) := by
    simp [OrdAddCommMonoid.nsmul, natMulAux, OrdAddCommMonoid.zero_add, OrdAddCommMonoid.add_assoc]
  have hre_l :
      (one + f (toSubset 74) + OrdAddCommMonoid.nsmul 2 one) +
      (one + f (toSubset 82) + OrdAddCommMonoid.nsmul 2 one) +
      (one + f (toSubset 84) + OrdAddCommMonoid.nsmul 2 one) =
      OrdAddCommMonoid.nsmul 9 one + (f (toSubset 84) + (f (toSubset 74) + f (toSubset 82))) := by
    have hA : ∀ a b c : M,
        (one + a + OrdAddCommMonoid.nsmul 2 one) +
        (one + b + OrdAddCommMonoid.nsmul 2 one) +
        (one + c + OrdAddCommMonoid.nsmul 2 one) =
        OrdAddCommMonoid.nsmul 9 one + (c + (a + b)) := by
      intro a b c
      simp only [OrdAddCommMonoid.nsmul, natMulAux, OrdAddCommMonoid.zero_add]
      have hcomm := @OrdAddCommMonoid.add_comm M _
      have hassoc := @OrdAddCommMonoid.add_assoc M _
      have h1 : ∀ x y : M, x + y = y + x := hcomm
      have h2 : ∀ x y z : M, (x + y) + z = x + (y + z) := hassoc
      rw [h2 one a, h2 one b, h2 one c]
      rw [h1 a (one + one), ← h2 one (one + one) a]
      rw [h1 b (one + one), ← h2 one (one + one) b]
      rw [h1 c (one + one), ← h2 one (one + one) c]
      let t := one + (one + one)
      have swap_mid : ∀ x y z w : M, (x + y) + (z + w) = (x + z) + (y + w) := by
        intro x y z w
        rw [h2 x y (z + w), ← h2 y z w, h1 y z, h2 z y w, ← h2 x z (y + w)]
      have : (t + a) + (t + b) + (t + c) = (t + t + t) + (c + (a + b)) := by
        rw [swap_mid t a t b, swap_mid (t + t) (a + b) t c, h1 (a + b) c]
      rw [this]
      simp only [t, h2]
    exact hA _ _ _
  rw [hrhs, hre_l] at r123
  have h14 : OrdAddCommMonoid.nsmul 14 one =
      OrdAddCommMonoid.nsmul 9 one + OrdAddCommMonoid.nsmul 5 one :=
    OrdAddCommMonoid.nsmul_add_left 9 5 one
  rw [h14]
  exact OrdAddCommMonoid.le_trans (OrdAddCommMonoid.add_le_add_left _ h5) r123

/-! ## Section 6: Exact Tightness (`triangleIncidence`, `d = 3`, `H_f^F(Cbar_7) = 7/3`) -/

/-- The 7 rotated triangles `T_i = {i, i+2, i+4 mod 7}` of `Cbar_7`. -/
def triHit (i : Fin 7) (S : Subset) : Bool :=
  S i || S (rot i 2) || S (rot i 4)

/-- Triangle-incidence rank function `g(S) = |{i ∈ Fin 7 : T_i ∩ S ≠ ∅}|`.
    Realized over every field `𝔽` by the `k = 3` block Haemers matrix `M = Bᵀ B`
    (where `B ∈ {0,1}^{7×21}` is the triangle–incidence matrix, `M_{vv} = I_3`,
    and `M_{uv} = 0` for non-edges `u ≁ v` in `Cbar_7`). -/
def triangleIncidence (S : Subset) : Nat :=
  OrdAddCommMonoid.sumFin 7 (fun i => if triHit i S then 1 else 0)

theorem triangleIncidence_univ : triangleIncidence Subset.univ = 7 := by
  decide

theorem triangleIncidence_empty : triangleIncidence Subset.empty = 0 := by
  decide

theorem triangleIncidence_mono {S T : Subset} (h : Subset.sub S T) :
    triangleIncidence S ≤ triangleIncidence T := by
  unfold triangleIncidence
  apply OrdAddCommMonoid.sumFin_le; intro i
  unfold triHit
  cases h1 : S i <;> cases h2 : S (rot i 2) <;> cases h3 : S (rot i 4) <;> simp
  · have := h (rot i 4) h3; simp [this]
  · have := h (rot i 2) h2; simp [this]
  · have := h (rot i 2) h2; simp [this]
  · have := h i h1; simp [this]
  · have := h i h1; simp [this]
  · have := h i h1; simp [this]
  · have := h i h1; simp [this]

theorem triangleIncidence_submod (A B : Subset) :
    triangleIncidence (Subset.union A B) + triangleIncidence (Subset.inter A B) ≤
      triangleIncidence A + triangleIncidence B := by
  unfold triangleIncidence
  rw [← OrdAddCommMonoid.sumFin_add, ← OrdAddCommMonoid.sumFin_add]
  apply OrdAddCommMonoid.sumFin_le; intro i
  unfold triHit Subset.union Subset.inter
  cases A i <;> cases B i <;>
  cases A (rot i 2) <;> cases B (rot i 2) <;>
  cases A (rot i 4) <;> cases B (rot i 4) <;> decide

/-- Every pair of vertices in the same triangle `T_i` is adjacent in `Cbar_7` (or equal). -/
theorem tri_clique_nonAdj_false (i v u : Fin 7)
    (hv : triHit i (Subset.singleton v) = true)
    (hu : triHit i (Subset.singleton u) = true)
    (hne : u ≠ v) : cbar7Adj u v = true := by
  revert i v u
  decide

/-- Each vertex `v : Fin 7` belongs to exactly 3 triangles `T_i`. -/
theorem vertex_in_three_triangles (v : Fin 7) :
    OrdAddCommMonoid.sumFin 7 (fun i => if triHit i (Subset.singleton v) then 1 else 0) = 3 := by
  revert v; decide

theorem triHit_insert (i v : Fin 7) (S : Subset) :
    triHit i (Subset.insert v S) = (triHit i (Subset.singleton v) || triHit i S) := by
  unfold triHit Subset.insert Subset.singleton
  cases decide (i = v) <;> cases S i <;>
  cases decide (rot i 2 = v) <;> cases S (rot i 2) <;>
  cases decide (rot i 4 = v) <;> cases S (rot i 4) <;> rfl

theorem triHit_singleton_of_triHit (i : Fin 7) (S : Subset) :
    triHit i S = true → ∃ u : Fin 7, S u = true ∧ triHit i (Subset.singleton u) = true := by
  unfold triHit Subset.singleton
  intro h
  cases h1 : S i
  · cases h2 : S (rot i 2)
    · cases h3 : S (rot i 4)
      · simp [h1, h2, h3] at h
      · exact ⟨rot i 4, h3, by simp⟩
    · exact ⟨rot i 2, h2, by simp⟩
  · exact ⟨i, h1, by simp⟩

theorem triangleIncidence_nonadj_add (v : Fin 7) (S : Subset) (hna : nonAdjTo v S) :
    triangleIncidence (Subset.insert v S) = triangleIncidence S + 3 := by
  have hdisj : ∀ i : Fin 7,
      triHit i (Subset.singleton v) = true → triHit i S = false := by
    intro i hv
    cases hS : triHit i S
    · rfl
    · obtain ⟨u, huS, hui⟩ := triHit_singleton_of_triHit i S hS
      have hne : u ≠ v := fun heq => by subst heq; rw [hna.1] at huS; cases huS
      have hadj := tri_clique_nonAdj_false i v u hv hui hne
      have hna_uv := hna.2 u huS
      rw [hadj] at hna_uv; cases hna_uv
  have hstep : triangleIncidence (Subset.insert v S) =
      OrdAddCommMonoid.sumFin 7
        (fun i => (if triHit i S then 1 else 0) +
                  (if triHit i (Subset.singleton v) then 1 else 0)) := by
    unfold triangleIncidence
    apply congrArg (OrdAddCommMonoid.sumFin 7); funext i
    rw [triHit_insert]
    cases hv : triHit i (Subset.singleton v)
    · simp
    · simp [hdisj i hv]
  rw [hstep, OrdAddCommMonoid.sumFin_add]
  have h3 := vertex_in_three_triangles v
  change triangleIncidence S + OrdAddCommMonoid.sumFin 7
      (fun i => if triHit i (Subset.singleton v) then 1 else 0) = triangleIncidence S + 3
  rw [h3]

theorem triangleIncidence_insert_le (v : Fin 7) (S : Subset) :
    triangleIncidence (Subset.insert v S) ≤ triangleIncidence S + 3 := by
  have hstep : triangleIncidence (Subset.insert v S) ≤
      OrdAddCommMonoid.sumFin 7
        (fun i => (if triHit i S then 1 else 0) +
                  (if triHit i (Subset.singleton v) then 1 else 0)) := by
    unfold triangleIncidence
    apply OrdAddCommMonoid.sumFin_le; intro i
    rw [triHit_insert]
    cases triHit i (Subset.singleton v) <;> cases triHit i S <;> decide
  rw [OrdAddCommMonoid.sumFin_add, vertex_in_three_triangles v] at hstep
  exact hstep

theorem triangleIncidence_le_card_aux :
    ∀ m (S : Subset), Subset.card S = m → triangleIncidence S ≤ m * 3
  | 0, S, hcard => by
    rw [Subset.card_eq_zero_iff S hcard, triangleIncidence_empty]; omega
  | m + 1, S, hcard => by
    obtain ⟨v, hv⟩ := Subset.card_pos_exists S (by omega)
    let S' : Subset := fun u => if u = v then false else S u
    have hrem : Subset.card S' + 1 = Subset.card S := Subset.card_remove_mem v S hv
    have ih := triangleIncidence_le_card_aux m S' (by omega)
    have heq : Subset.insert v S' = S := by
      apply Subset.ext; intro u
      simp only [Subset.insert, S']
      by_cases h1 : u = v
      · subst h1; simp [hv]
      · simp [h1]
    have hle := triangleIncidence_insert_le v S'
    rw [heq] at hle
    omega

theorem triangleIncidence_satisfies_axioms : SubmodHaemersRank 3 triangleIncidence where
  le_card := fun S => triangleIncidence_le_card_aux (Subset.card S) S rfl
  mono := triangleIncidence_mono
  submod := triangleIncidence_submod
  empty_eq := triangleIncidence_empty
  nonadj_add := triangleIncidence_nonadj_add

/-- **Exact Equality Theorem (`H_f^F(Cbar_7) = 7/3`):**
    1. Upper bound (tightness): `triangleIncidence` satisfies all `SubmodHaemersRank 3`
       axioms (realized by a `k = 3` block Haemers matrix over every field) with
       `f(V) = 7/3`.
    2. Lower bound (10-row certificate): every `SubmodHaemersRank d f` satisfies
       `7 * d ≤ 3 * f(V)`, i.e., `f(V)/d ≥ 7/3`. -/
theorem cbar7_haemers_exact_7_3 :
    (SubmodHaemersRank 3 triangleIncidence ∧ triangleIncidence Subset.univ = 7) ∧
    (∀ d (f : Subset → Nat), SubmodHaemersRank d f → 7 * d ≤ 3 * f Subset.univ) :=
  ⟨⟨triangleIncidence_satisfies_axioms, triangleIncidence_univ⟩,
   fun _ _ hf => cbar7_haemers_ge_7_3_scaled hf⟩

/-! ## Section 7: Necessity Counterexample (`U_{2,7}` Uniform Matroid) -/

/-- Every independent set of `Cbar_7` (clique of `C_7`) has cardinality `≤ 2`. -/
theorem cbar7_indep_card_le_2 (I : Subset) (hind : isIndep I) : Subset.card I ≤ 2 := by
  have hm := toMask_lt_128 I
  have heq := toSubset_toMask I
  have hindm : isIndepMask (toMask I) = true := by
    unfold isIndepMask
    apply List.all_eq_true.mpr; intro u _
    apply List.all_eq_true.mpr; intro v _
    cases hu : maskBit (toMask I) u
    · simp
    · cases hv : maskBit (toMask I) v
      · simp
      · have hu' : I u = true := by rw [← heq]; exact hu
        have hv' : I v = true := by rw [← heq]; exact hv
        simp [hind u v hu' hv']
  have hall : ∀ m : Nat, m < 128 → isIndepMask m = true → popcount m ≤ 2 := by
    decide
  rw [← heq, card_toSubset_eq_popcount]
  exact hall (toMask I) hm hindm

/-- Uniform matroid `U_{2,7}`: `f(S) = min(|S|, 2)`. -/
def uniformMatroid2 (S : Subset) : Nat := min (Subset.card S) 2

/-- Without `nonadj_add`, the weaker axioms (`0 ≤ f ≤ |S|`, `mono`, `submod`,
    `f(∅) = 0`, and `f(I) = |I|` for every independent set `I` of `Cbar_7`)
    are strictly too weak to prove `f(V) ≥ 7/3`. -/
theorem uniformMatroid2_refutes_weak_axioms :
    (∀ S, uniformMatroid2 S ≤ Subset.card S) ∧
    (∀ S T, Subset.sub S T → uniformMatroid2 S ≤ uniformMatroid2 T) ∧
    (∀ A B, uniformMatroid2 (Subset.union A B) + uniformMatroid2 (Subset.inter A B) ≤
            uniformMatroid2 A + uniformMatroid2 B) ∧
    uniformMatroid2 Subset.empty = 0 ∧
    (∀ I, isIndep I → uniformMatroid2 I = Subset.card I) ∧
    3 * uniformMatroid2 Subset.univ < 7 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro S; exact Nat.min_le_left _ _
  · intro S T h
    have hc := Subset.card_mono h
    unfold uniformMatroid2; omega
  · intro A B
    have hc := Subset.card_union_add_inter A B
    have h1 : Subset.card (Subset.inter A B) ≤ Subset.card A :=
      Subset.card_mono (fun _ h => ((Bool.and_eq_true _ _).mp h).1)
    have h2 : Subset.card (Subset.inter A B) ≤ Subset.card B :=
      Subset.card_mono (fun _ h => ((Bool.and_eq_true _ _).mp h).2)
    unfold uniformMatroid2; omega
  · unfold uniformMatroid2; rw [Subset.card_empty]; rfl
  · intro I hind
    have hle := cbar7_indep_card_le_2 I hind
    unfold uniformMatroid2; omega
  · unfold uniformMatroid2
    have : Subset.card Subset.univ = 7 := by decide
    rw [this]; decide

/-! ## Section 8: Kernel Axiom Audit -/

#print axioms cbar7_haemers_cert10_gen
#print axioms cbar7_haemers_cert10_scaled
#print axioms cbar7_haemers_ge_7_3_scaled
#print axioms cbar7_cert10_signed_int
#print axioms cbar7_cert10_signed_int_implies
#print axioms cbar7_haemers_unit_ge_3
#print axioms cbar7_haemers_ge_7_3_Q
#print axioms cbar7_cert10_manual_ineq
#print axioms cert10_exact_rows_match_p1_sl_w1
#print axioms cert10_valid_and_balanced
#print axioms cert10_nonzero_signed_coeffs
#print axioms cbar7_haemers_exact_7_3
#print axioms uniformMatroid2_refutes_weak_axioms
#print axioms vartheta_cbar7_lt_seven_thirds_of_rho_gt_3_2
#print axioms minimal_poly_rho_bracket

end HaemersCbar7Exact

