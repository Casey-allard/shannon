/-!
# Bucket 34: Hard-Core Neutral-Flip Count `N_0(d) = 5^d - 3^d` and `c_1..c_4` Wrapping-Girth Independence

Standalone pure Lean 4.32.2 module (`Init` only, zero external imports, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms).

Formally proves the exact combinatorial core of Bucket 34 (`p1_sm_w1`, `p1_sm_w2` /
`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §8):

1. **Product Graph Framework (`Vec α d`, `C_n^{⊠d}`, Exact Coordinate-Wise Counting)**
   - Recursive tuple type `Vec α d` with explicit bijection `vecEquivFun : Vec α d ≃ (Fin d → α)`.
   - Duplicate-free complete enumeration `allVec n d` of length `n ^ d`.
   - Exact product counting `count_allCoord` and difference corollary `count_allCoord_diff`.
   - Strong-product adjacency `strongClose n d u v` via Lee distance `leeDist n a b ≤ 1`,
     with reflexivity, symmetry, and translation invariance.

2. **Part A — Exact Neutral-Flip Theorem `N_0(d) = 5^d - 3^d` on `C_7^{⊠d}` (and `4^d - 2^d` on `C_5^{⊠d}`)**
   - Canonical 3-coset ground state `I0_7 d = {0, 2, 4}^d`: independent set of exact size `3 ^ d`.
   - Exact multiplicativity for ALL `d : Nat` and ALL `v ∈ Z_7^d`:
     `closedNbrInterCard_I0_7 d v = 2 ^ m2_7 v`, where `m2_7 v = |{j : v_j ∈ {1, 3}}|`.
   - Exact neutral-flip characterization: `IsNeutralFlip_7 d v ↔ (allCoord neutral7 v ∧ ¬ I0_7 d v)`.
   - Exact swap preservation: every neutral flip `v` has a UNIQUE conflict `w ∈ N[v] ∩ I0_7`,
     and `(I0_7 \ {w}) ∪ {v}` is an independent set of exact size `3 ^ d`.
   - **Main Theorem `N0_7_eq`:** For ALL `d : Nat`, `neutralFlipCount_7 d = 5 ^ d - 3 ^ d`.
   - Exact table for `d = 1..7` (`[2, 16, 98, 544, 2882, 14896, 75938]`),
     `3 ^ d < 5 ^ d - 3 ^ d` for all `d ≥ 2`, `75938 > 34 * 2187` at `d = 7`,
     double-counting `∑_v |N[v] ∩ I0_7| = 9 ^ d`, and exact `m_2`-stratum count
     `C(d, k) * 2 ^ k * 5 ^ (d - k)`.
   - Full `C_5^{⊠d}` calibration (`I0_5 = {0, 2}^d`): `N0_5_eq : neutralFlipCount_5 d = 4 ^ d - 2 ^ d`
     and table `d = 1..5` (`[2, 12, 56, 240, 992]`).

3. **Part B — Exact Wrapping-Girth Blindness: `c_1..c_4` Independence for ALL `d : Nat`, ALL `n, m ≥ 5`**
   - Exact Ursell functions `ursell2`, `ursell3`, `ursell4` (alternating sum over spanning connected
     subgraphs of the incompatibility graph `H`).
   - Exact pointwise partition expansions over `Int` for `k = 2, 3, 4` (all `2^1, 2^3, 2^6` Boolean
     configurations), yielding the exact finite-graph Mayer/cluster identities `mayer_eq_ursell2`,
     `mayer_eq_ursell3`, `mayer_eq_ursell4`.
   - Vertex-transitivity reduction: `totalUrsell_k(C_n^{⊠d}) = n ^ d * rootedUrsell_k(n, d)`.
   - Exact 1D arc-lifting bijection for ALL `n ≥ 5` and `k ∈ {3, 4}` (pigeonhole missing vertex
     `gap`, rotation `rotGap`, diameter bound `≤ k - 1`, no-wrap equivalence `intToZMod_eq_iff` /
     `intToZMod_close_iff`), lifted coordinate-wise to ALL `d : Nat`.
   - **Main Theorem `c1_to_c4_indep_of_girth`:** For ALL `d : Nat` and ALL `n, m ≥ 5`, the normalized
     Mayer/cluster coefficients `c_1^{(d)}, c_2^{(d)}, c_3^{(d)}, c_4^{(d)}` agree identically on
     `C_n^{⊠d}` and `C_m^{⊠d}` (expressed without denominators as exact `Int` equalities).
   - Explicit specialization `c1_to_c4_C5_eq_C7_eq_C9` and exact `d = 1` values `(1, -3, 20, -210)`
     (i.e. `c_1 = 1, c_2 = -3/2, c_3 = 10/3, c_4 = -35/4`).

4. **Part C — Sharpness at `k = 5`: Wrapping 5-Walk Count `53^d - 51^d` and Exact `c_1..c_5` Values**
   - Exact counts over `{-1, 0, 1}^5`: `51` zero-sum (non-wrapping) walks, `53` mod-5 closed walks
     (`51 + 2` wrapping `(+1)^5, (-1)^5`), `51` mod-7 closed walks (`0` wrapping).
   - For ALL `d : Nat`: `closed5Walks_5_eq : = 53 ^ d`, `closed5Walks_7_eq : = 51 ^ d`,
     `wrapping5Walks_diff_eq : = 53 ^ d - 51 ^ d`.
   - Exact Lean-checked values of `c_1..c_5` on `C_5, C_7, C_9, C_5^2, C_7^2`, confirming
     `c_1..c_4` equality and `10 * (c_5(C_5^d) - c_5(C_7^d)) = -(53^d - 51^d)` at `d = 1, 2`.

NOTE: This module certifies closed Bucket 34 combinatorial obstructions (exponential neutral-flip
instability and finite-order Mayer blindness to wrapping 7-cycles). It does NOT certify any upper
bound on `Θ(C_7)` below `ϑ(C_7) = 3.3176672073940954`.
-/

namespace Bucket34NeutralFlips

/-! ## Section 0: Small `Init`-Only List, Counting, and Bijection Helpers -/

private theorem nodup_singleton' {α : Type} (a : α) : [a].Nodup :=
  List.nodup_cons.mpr ⟨List.not_mem_nil, List.nodup_nil⟩

private theorem nodup_filter {α : Type} {l : List α} (p : α → Bool) (hnd : l.Nodup) :
    (l.filter p).Nodup := by
  induction l with
  | nil => exact List.nodup_nil
  | cons a rest ih =>
    have ⟨han, hrnd⟩ := List.nodup_cons.mp hnd
    cases hp : p a
    · simp only [List.filter_cons, hp, Bool.false_eq_true, ite_false]; exact ih hrnd
    · simp only [List.filter_cons, hp, ite_true]
      exact List.nodup_cons.mpr ⟨fun hm => han (List.mem_filter.mp hm).1, ih hrnd⟩

def countFilter {α : Type} (l : List α) (p : α → Bool) : Nat :=
  (l.filter p).length

def sumMap {α : Type} (l : List α) (f : α → Nat) : Nat :=
  match l with
  | [] => 0
  | x :: xs => f x + sumMap xs f

def sumMapInt {α : Type} (l : List α) (f : α → Int) : Int :=
  match l with
  | [] => 0
  | x :: xs => f x + sumMapInt xs f

theorem countFilter_cons {α : Type} (x : α) (xs : List α) (p : α → Bool) :
    countFilter (x :: xs) p = (if p x then 1 else 0) + countFilter xs p := by
  unfold countFilter
  cases h : p x <;> simp [h, Nat.add_comm]

theorem countFilter_append {α : Type} (l₁ l₂ : List α) (p : α → Bool) :
    countFilter (l₁ ++ l₂) p = countFilter l₁ p + countFilter l₂ p := by
  unfold countFilter
  simp [List.filter_append, List.length_append]

theorem countFilter_flatMap {α β : Type} (l : List α) (f : α → List β) (p : β → Bool) :
    countFilter (l.flatMap f) p = sumMap l (fun a => countFilter (f a) p) := by
  induction l with
  | nil => simp [countFilter, sumMap]
  | cons a rest ih => simp [List.flatMap_cons, countFilter_append, sumMap, ih]

theorem countFilter_map {α β : Type} (l : List α) (f : α → β) (p : β → Bool) :
    countFilter (l.map f) p = countFilter l (fun a => p (f a)) := by
  induction l with
  | nil => simp [countFilter]
  | cons a rest ih => simp [countFilter_cons, ih]

theorem countFilter_congr {α : Type} {l : List α} {p q : α → Bool}
    (h : ∀ x ∈ l, p x = q x) : countFilter l p = countFilter l q := by
  induction l with
  | nil => rfl
  | cons a rest ih =>
    simp [countFilter_cons, h a (List.mem_cons_self ..),
      ih (fun x hx => h x (List.mem_cons_of_mem _ hx))]

theorem countFilter_add_not {α : Type} (l : List α) (p : α → Bool) :
    countFilter l p + countFilter l (fun x => !p x) = l.length := by
  induction l with
  | nil => rfl
  | cons a rest ih =>
    rw [countFilter_cons, countFilter_cons]
    cases hp : p a <;> simp [List.length_cons] <;> omega

theorem countFilter_split {α : Type} (l : List α) (p q : α → Bool) :
    countFilter l p =
      countFilter l (fun x => p x && q x) + countFilter l (fun x => p x && !q x) := by
  induction l with
  | nil => rfl
  | cons a rest ih =>
    rw [countFilter_cons, countFilter_cons, countFilter_cons]
    cases p a <;> cases q a <;> simp [ih] <;> omega

theorem countFilter_and_eq_sub {α : Type} (l : List α) (p q : α → Bool)
    (hsub : ∀ x ∈ l, q x = true → p x = true) :
    countFilter l (fun x => p x && !q x) = countFilter l p - countFilter l q := by
  have hsp := countFilter_split l p q
  have hcong : countFilter l (fun x => p x && q x) = countFilter l q :=
    countFilter_congr fun x hx => by
      cases hq : q x
      · simp
      · simp [hsub x hx hq]
  omega

theorem countFilter_eq_one_iff {α : Type} {l : List α} (hnd : l.Nodup) {p : α → Bool} :
    countFilter l p = 1 ↔ ∃ x ∈ l, p x = true ∧ ∀ y ∈ l, p y = true → y = x := by
  induction l with
  | nil => simp [countFilter]
  | cons a rest ih =>
    have ⟨han, hnd'⟩ := List.nodup_cons.mp hnd
    rw [countFilter_cons]
    cases hpa : p a
    · simp only [Bool.false_eq_true, ite_false, Nat.zero_add]
      rw [ih hnd']
      constructor
      · rintro ⟨x, hx, hpx, huniq⟩
        refine ⟨x, List.mem_cons_of_mem _ hx, hpx, fun y hy hpy => ?_⟩
        cases hy with
        | head => simp [hpa] at hpy
        | tail _ hmem => exact huniq y hmem hpy
      · rintro ⟨x, hx, hpx, huniq⟩
        cases hx with
        | head => simp [hpa] at hpx
        | tail _ hmem =>
          exact ⟨x, hmem, hpx, fun y hy hpy => huniq y (List.mem_cons_of_mem _ hy) hpy⟩
    · simp only [ite_true]
      constructor
      · intro hc
        have hzero : countFilter rest p = 0 := by omega
        refine ⟨a, List.mem_cons_self .., hpa, fun y hy hpy => ?_⟩
        cases hy with
        | head => rfl
        | tail _ hmem =>
          have hnil : rest.filter p = [] := List.eq_nil_of_length_eq_zero hzero
          have hmemf : y ∈ rest.filter p := List.mem_filter.mpr ⟨hmem, hpy⟩
          rw [hnil] at hmemf
          cases hmemf
      · rintro ⟨x, _, _, huniq⟩
        have hxa : x = a := (huniq a (List.mem_cons_self ..) hpa).symm
        subst hxa
        have hnil : rest.filter p = [] := by
          cases hf : rest.filter p with
          | nil => rfl
          | cons z zs =>
            have hz : z ∈ rest.filter p := hf ▸ List.mem_cons_self ..
            have ⟨hzr, hpz⟩ := List.mem_filter.mp hz
            exact absurd ((huniq z (List.mem_cons_of_mem _ hzr) hpz) ▸ hzr) han
        have hz : countFilter rest p = 0 := by unfold countFilter; simp [hnil]
        omega

theorem sumMap_ite_eq_countFilter {α : Type} (l : List α) (p : α → Bool) :
    sumMap l (fun x => if p x then 1 else 0) = countFilter l p := by
  induction l with
  | nil => rfl
  | cons a rest ih => simp [sumMap, countFilter_cons, ih]

theorem sumMap_mul_const {α : Type} (l : List α) (f : α → Nat) (c : Nat) :
    sumMap l (fun a => f a * c) = sumMap l f * c := by
  induction l with
  | nil => simp [sumMap]
  | cons _ _ ih => simp [sumMap, ih, Nat.add_mul]

theorem sumMap_const_mul {α : Type} (l : List α) (c : Nat) (f : α → Nat) :
    sumMap l (fun a => c * f a) = c * sumMap l f := by
  induction l with
  | nil => simp [sumMap]
  | cons a rest ih => simp [sumMap, ih, Nat.mul_add]

theorem sumMap_congr {α : Type} {l : List α} {f g : α → Nat}
    (h : ∀ x ∈ l, f x = g x) : sumMap l f = sumMap l g := by
  induction l with
  | nil => rfl
  | cons a rest ih =>
    simp [sumMap, h a (List.mem_cons_self ..),
      ih (fun x hx => h x (List.mem_cons_of_mem _ hx))]

theorem sumMap_append {α : Type} (l₁ l₂ : List α) (f : α → Nat) :
    sumMap (l₁ ++ l₂) f = sumMap l₁ f + sumMap l₂ f := by
  induction l₁ with
  | nil => simp [sumMap]
  | cons _ _ ih => simp [sumMap, ih, Nat.add_assoc]

theorem sumMap_flatMap {α β : Type} (l : List α) (f : α → List β) (g : β → Nat) :
    sumMap (l.flatMap f) g = sumMap l (fun a => sumMap (f a) g) := by
  induction l with
  | nil => simp [sumMap]
  | cons _ _ ih => simp [List.flatMap_cons, sumMap_append, sumMap, ih]

theorem sumMap_map {α β : Type} (l : List α) (f : α → β) (g : β → Nat) :
    sumMap (l.map f) g = sumMap l (fun a => g (f a)) := by
  induction l with
  | nil => simp [sumMap]
  | cons _ _ ih => simp [sumMap, ih]

theorem sumMapInt_append {α : Type} (l₁ l₂ : List α) (f : α → Int) :
    sumMapInt (l₁ ++ l₂) f = sumMapInt l₁ f + sumMapInt l₂ f := by
  induction l₁ with
  | nil => simp [sumMapInt]
  | cons _ _ ih => simp [sumMapInt, ih, Int.add_assoc]

theorem sumMapInt_flatMap {α β : Type} (l : List α) (f : α → List β) (g : β → Int) :
    sumMapInt (l.flatMap f) g = sumMapInt l (fun a => sumMapInt (f a) g) := by
  induction l with
  | nil => simp [sumMapInt]
  | cons _ _ ih => simp [List.flatMap_cons, sumMapInt_append, sumMapInt, ih]

theorem sumMapInt_map {α β : Type} (l : List α) (f : α → β) (g : β → Int) :
    sumMapInt (l.map f) g = sumMapInt l (fun a => g (f a)) := by
  induction l with
  | nil => simp [sumMapInt]
  | cons _ _ ih => simp [sumMapInt, ih]

theorem sumMapInt_const {α : Type} (l : List α) (c : Int) :
    sumMapInt l (fun _ => c) = (l.length : Int) * c := by
  induction l with
  | nil => simp [sumMapInt]
  | cons _ rest ih =>
    change c + sumMapInt rest (fun _ => c) = ((rest.length + 1 : Nat) : Int) * c
    rw [ih, Int.natCast_add, Int.add_mul]
    simp [Int.add_comm]

theorem sumMapInt_add {α : Type} (l : List α) (f g : α → Int) :
    sumMapInt l (fun a => f a + g a) = sumMapInt l f + sumMapInt l g := by
  induction l with
  | nil => rfl
  | cons _ _ ih => simp only [sumMapInt, ih]; omega

theorem sumMapInt_mul_const {α : Type} (l : List α) (f : α → Int) (c : Int) :
    sumMapInt l (fun a => f a * c) = sumMapInt l f * c := by
  induction l with
  | nil => simp [sumMapInt]
  | cons _ _ ih => simp [sumMapInt, ih, Int.add_mul]

theorem sumMapInt_const_mul {α : Type} (l : List α) (c : Int) (f : α → Int) :
    sumMapInt l (fun a => c * f a) = c * sumMapInt l f := by
  induction l with
  | nil => simp [sumMapInt]
  | cons _ _ ih => simp [sumMapInt, ih, Int.mul_add]

theorem sumMapInt_congr {α : Type} {l : List α} {f g : α → Int}
    (h : ∀ x ∈ l, f x = g x) : sumMapInt l f = sumMapInt l g := by
  induction l with
  | nil => rfl
  | cons a rest ih =>
    simp [sumMapInt, h a (List.mem_cons_self ..),
      ih (fun x hx => h x (List.mem_cons_of_mem _ hx))]

theorem sumMapInt_perm {α : Type} {l₁ l₂ : List α} (hp : l₁.Perm l₂) (f : α → Int) :
    sumMapInt l₁ f = sumMapInt l₂ f := by
  induction hp with
  | nil => rfl
  | cons _ _ ih => simp [sumMapInt, ih]
  | swap _ _ _ => simp only [sumMapInt]; omega
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

theorem nodup_of_append {α : Type} {xs ys : List α}
    (hx : xs.Nodup) (hy : ys.Nodup) (hdisj : ∀ a, a ∈ xs → a ∈ ys → False) :
    (xs ++ ys).Nodup := by
  induction xs with
  | nil => simpa using hy
  | cons x rest ih =>
    have ⟨hxn, hx'⟩ := List.nodup_cons.mp hx
    refine List.nodup_cons.mpr ⟨?_, ih hx' (fun a ha => hdisj a (List.mem_cons_of_mem _ ha))⟩
    intro hm
    cases List.mem_append.mp hm with
    | inl h => exact hxn h
    | inr h => exact hdisj x (List.mem_cons_self ..) h

theorem nodup_map_of_inj {α β : Type} {xs : List α} {f : α → β}
    (hnd : xs.Nodup) (hinj : ∀ a ∈ xs, ∀ b ∈ xs, f a = f b → a = b) : (xs.map f).Nodup := by
  induction xs with
  | nil => exact List.nodup_nil
  | cons x rest ih =>
    have ⟨hxn, hx'⟩ := List.nodup_cons.mp hnd
    refine List.nodup_cons.mpr ⟨?_, ih hx' (fun a ha b hb =>
      hinj a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb))⟩
    intro hm
    rcases List.mem_map.mp hm with ⟨y, hy, hfy⟩
    exact hxn (hinj y (List.mem_cons_of_mem _ hy) x (List.mem_cons_self ..) hfy ▸ hy)

theorem nodup_flatMap {α β : Type} {xs : List α} {f : α → List β}
    (hnd : xs.Nodup)
    (hf : ∀ a ∈ xs, (f a).Nodup)
    (hdisj : ∀ a ∈ xs, ∀ b ∈ xs, a ≠ b → ∀ y, y ∈ f a → y ∈ f b → False) :
    (xs.flatMap f).Nodup := by
  induction xs with
  | nil => exact List.nodup_nil
  | cons x rest ih =>
    have ⟨hxn, hx'⟩ := List.nodup_cons.mp hnd
    rw [List.flatMap_cons]
    refine nodup_of_append (hf x (List.mem_cons_self ..)) ?_ ?_
    · exact ih hx' (fun a ha => hf a (List.mem_cons_of_mem _ ha))
        (fun a ha b hb hab => hdisj a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb) hab)
    · intro y hy1 hy2
      rcases List.mem_flatMap.mp hy2 with ⟨b, hb, hyb⟩
      exact hdisj x (List.mem_cons_self ..) b (List.mem_cons_of_mem _ hb)
        (fun heq => hxn (heq ▸ hb)) y hy1 hyb

theorem perm_of_nodup_equiv {α : Type} [DecidableEq α] {xs ys : List α}
    (hx : xs.Nodup) (hy : ys.Nodup) (hiff : ∀ a, a ∈ xs ↔ a ∈ ys) : xs.Perm ys := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => exact List.Perm.nil
    | cons y _ => exact absurd ((hiff y).mpr (List.mem_cons_self ..)) List.not_mem_nil
  | cons x rest ih =>
    have ⟨hxn, hx'⟩ := List.nodup_cons.mp hx
    have hxin : x ∈ ys := (hiff x).mp (List.mem_cons_self ..)
    have hp : ys.Perm (x :: ys.erase x) := List.perm_cons_erase hxin
    have hy' : (ys.erase x).Nodup := hy.erase x
    have hiff' : ∀ a, a ∈ rest ↔ a ∈ ys.erase x := fun a => by
      constructor
      · intro ha
        have hne : a ≠ x := fun heq => hxn (by cases heq; exact ha)
        exact (List.mem_erase_of_ne hne).mpr
          ((hiff a).mp (List.mem_cons_of_mem _ ha))
      · intro ha
        have hne : a ≠ x := fun heq => hy.not_mem_erase (heq ▸ ha)
        cases (hiff a).mpr (List.mem_of_mem_erase ha) with
        | head => exact absurd rfl hne
        | tail _ h => exact h
    exact (List.Perm.cons x (ih hx' hy' hiff')).trans hp.symm

theorem sumMapInt_bij {α β : Type} [DecidableEq β]
    {xs : List α} {ys : List β} (hx : xs.Nodup) (hy : ys.Nodup)
    (f : α → β) (g : α → Int) (h : β → Int)
    (hmem : ∀ a ∈ xs, f a ∈ ys)
    (hinj : ∀ a ∈ xs, ∀ b ∈ xs, f a = f b → a = b)
    (hsurj : ∀ b ∈ ys, ∃ a ∈ xs, f a = b)
    (hval : ∀ a ∈ xs, g a = h (f a)) :
    sumMapInt xs g = sumMapInt ys h := by
  have h1 : sumMapInt xs g = sumMapInt (xs.map f) h := by
    rw [sumMapInt_map]; exact sumMapInt_congr hval
  have hiff : ∀ b, b ∈ xs.map f ↔ b ∈ ys := fun b =>
    ⟨fun hb => by rcases List.mem_map.mp hb with ⟨a, ha, rfl⟩; exact hmem a ha,
     fun hb => by rcases hsurj b hb with ⟨a, ha, rfl⟩; exact List.mem_map.mpr ⟨a, ha, rfl⟩⟩
  rw [h1]
  exact sumMapInt_perm (perm_of_nodup_equiv (nodup_map_of_inj hx hinj) hy hiff) h

private theorem flatMap_map_length {α β γ : Type} (l : List α) (m : List β) (f : α → β → γ) :
    (l.flatMap fun x => m.map fun y => f x y).length = l.length * m.length := by
  induction l with
  | nil => simp
  | cons _ _ ih =>
    simp [List.flatMap_cons, List.length_append, List.length_map, ih, Nat.succ_mul, Nat.add_comm]

/-! ## Section 1: Exact `Vec α d`, `Fin n` Enumeration, and Product Counting -/

abbrev Vec (α : Type) : Nat → Type
  | 0 => PUnit
  | d + 1 => α × Vec α d

instance instDecEqVec {α : Type} [DecidableEq α] : (d : Nat) → DecidableEq (Vec α d)
  | 0 => inferInstanceAs (DecidableEq PUnit)
  | d + 1 =>
    letI := instDecEqVec (α := α) d
    inferInstanceAs (DecidableEq (α × Vec α d))

def vecGet {α : Type} : {d : Nat} → Vec α d → Fin d → α
  | 0, _, i => nomatch i
  | _ + 1, (x, _), ⟨0, _⟩ => x
  | _ + 1, (_, xs), ⟨k + 1, hk⟩ => vecGet xs ⟨k, Nat.lt_of_succ_lt_succ hk⟩

def vecOfFun {α : Type} : {d : Nat} → (Fin d → α) → Vec α d
  | 0, _ => PUnit.unit
  | _ + 1, f => (f ⟨0, Nat.zero_lt_succ _⟩,
      vecOfFun (fun i => f ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩))

theorem vecGet_vecOfFun {α : Type} : {d : Nat} → (f : Fin d → α) → ∀ i, vecGet (vecOfFun f) i = f i
  | 0, _, i => nomatch i
  | _ + 1, _, ⟨0, _⟩ => rfl
  | _ + 1, f, ⟨k + 1, hk⟩ => vecGet_vecOfFun (fun i => f ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩)
      ⟨k, Nat.lt_of_succ_lt_succ hk⟩

theorem vecOfFun_vecGet {α : Type} : {d : Nat} → (v : Vec α d) → vecOfFun (vecGet v) = v
  | 0, PUnit.unit => rfl
  | _ + 1, (_, xs) => by simp [vecOfFun, vecGet, vecOfFun_vecGet xs]

structure MyEquiv (α β : Type) where
  toFun : α → β
  invFun : β → α
  left_inv : ∀ a, invFun (toFun a) = a
  right_inv : ∀ b, toFun (invFun b) = b

def vecEquivFun (α : Type) (d : Nat) : MyEquiv (Vec α d) (Fin d → α) where
  toFun := vecGet
  invFun := vecOfFun
  left_inv := vecOfFun_vecGet
  right_inv := fun f => funext (vecGet_vecOfFun f)

def allFin : (n : Nat) → List (Fin n)
  | 0 => []
  | n + 1 => (allFin n).map (fun i => ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) ++ [⟨n, Nat.lt_succ_self n⟩]

theorem allFin_mem : {n : Nat} → ∀ i : Fin n, i ∈ allFin n
  | 0, i => nomatch i
  | n + 1, ⟨k, hk⟩ => by
    unfold allFin
    by_cases h : k < n
    · exact List.mem_append_left _ (List.mem_map.mpr ⟨⟨k, h⟩, allFin_mem ⟨k, h⟩, rfl⟩)
    · have heq : k = n := by omega
      subst heq
      exact List.mem_append_right _ (List.mem_cons_self ..)

theorem allFin_length : (n : Nat) → (allFin n).length = n
  | 0 => rfl
  | n + 1 => by simp [allFin, List.length_append, List.length_map, allFin_length n]

theorem allFin_nodup : (n : Nat) → (allFin n).Nodup
  | 0 => List.nodup_nil
  | n + 1 => by
    unfold allFin
    refine nodup_of_append ?_ (nodup_singleton' _) ?_
    · refine nodup_map_of_inj (allFin_nodup n) ?_
      intro a _ b _ h
      exact Fin.ext (show a.val = b.val from congrArg (fun x : Fin (n + 1) => x.val) h)
    · intro a ha hb
      rcases List.mem_map.mp ha with ⟨x, _, rfl⟩
      simp only [List.mem_singleton] at hb
      exact Nat.ne_of_lt x.isLt (congrArg Fin.val hb)

def allVec (n : Nat) : (d : Nat) → List (Vec (Fin n) d)
  | 0 => [PUnit.unit]
  | d + 1 => (allFin n).flatMap fun x => (allVec n d).map fun xs => (x, xs)

theorem allVec_mem (n : Nat) : {d : Nat} → ∀ v : Vec (Fin n) d, v ∈ allVec n d
  | 0, PUnit.unit => List.mem_cons_self ..
  | _ + 1, (x, xs) =>
    List.mem_flatMap.mpr ⟨x, allFin_mem x, List.mem_map.mpr ⟨xs, allVec_mem n xs, rfl⟩⟩

theorem allVec_nodup (n : Nat) : (d : Nat) → (allVec n d).Nodup
  | 0 => nodup_singleton' _
  | d + 1 => by
    unfold allVec
    refine nodup_flatMap (allFin_nodup n) ?_ ?_
    · intro _ _; exact nodup_map_of_inj (allVec_nodup n d) (fun _ _ _ _ h => congrArg Prod.snd h)
    · intro _ _ _ _ hxy _ hz1 hz2
      rcases List.mem_map.mp hz1 with ⟨_, _, rfl⟩
      rcases List.mem_map.mp hz2 with ⟨_, _, h⟩
      exact hxy (congrArg Prod.fst h).symm

theorem allVec_length (n : Nat) : (d : Nat) → (allVec n d).length = n ^ d
  | 0 => rfl
  | d + 1 => by
    unfold allVec
    rw [flatMap_map_length, allFin_length, allVec_length n d, Nat.pow_succ, Nat.mul_comm]

def allCoord {α : Type} (p : α → Bool) : {d : Nat} → Vec α d → Bool
  | 0, _ => true
  | _ + 1, (x, xs) => p x && allCoord p xs

def countFin (n : Nat) (p : Fin n → Bool) : Nat :=
  countFilter (allFin n) p

theorem count_allCoord (n : Nat) (p : Fin n → Bool) :
    (d : Nat) → countFilter (allVec n d) (allCoord p) = (countFin n p) ^ d
  | 0 => by simp [countFilter, allVec, allCoord]
  | d + 1 => by
    unfold allVec
    rw [countFilter_flatMap]
    have hinner : ∀ x : Fin n,
        countFilter ((allVec n d).map fun xs => (x, xs)) (allCoord p (d := d + 1)) =
          (if p x then 1 else 0) * countFilter (allVec n d) (allCoord p) := by
      intro x
      rw [countFilter_map]
      cases hx : p x
      · simp [allCoord, hx, countFilter]
      · simp [allCoord, hx]
    simp only [hinner]
    rw [sumMap_mul_const, sumMap_ite_eq_countFilter, count_allCoord n p d, Nat.pow_succ, Nat.mul_comm]
    rfl

theorem allCoord_mono {α : Type} {p q : α → Bool} (hsub : ∀ x, q x = true → p x = true) :
    {d : Nat} → ∀ v : Vec α d, allCoord q v = true → allCoord p v = true
  | 0, _, _ => rfl
  | _ + 1, (x, xs), hv => by
    simp only [allCoord, Bool.and_eq_true] at hv ⊢
    exact ⟨hsub x hv.1, allCoord_mono hsub xs hv.2⟩

/-- Product-difference counting: `|{v ∈ (Fin n)^d : (∀j, p v_j) ∧ ¬(∀j, q v_j)}| = |p|^d - |q|^d`. -/
theorem count_allCoord_diff (n : Nat) (p q : Fin n → Bool) (d : Nat)
    (hsub : ∀ x : Fin n, q x = true → p x = true) :
    countFilter (allVec n d) (fun v => allCoord p v && !allCoord q v) =
      (countFin n p) ^ d - (countFin n q) ^ d := by
  rw [countFilter_and_eq_sub _ _ _ (fun v _ hv => allCoord_mono hsub v hv)]
  rw [count_allCoord, count_allCoord]

def prodNat {α : Type} (f : α → Nat) : {d : Nat} → Vec α d → Nat
  | 0, _ => 1
  | _ + 1, (x, xs) => f x * prodNat f xs

theorem sumMap_prodNat (n : Nat) (f : Fin n → Nat) :
    (d : Nat) → sumMap (allVec n d) (prodNat f) = (sumMap (allFin n) f) ^ d
  | 0 => by simp [allVec, sumMap, prodNat]
  | d + 1 => by
    unfold allVec
    rw [sumMap_flatMap]
    have hinner : ∀ x : Fin n,
        sumMap ((allVec n d).map fun xs => (x, xs)) (prodNat f (d := d + 1)) =
          f x * sumMap (allVec n d) (prodNat f) := by
      intro x; rw [sumMap_map]; simpa [prodNat] using sumMap_const_mul (allVec n d) (f x) (prodNat f)
    simp only [hinner]
    rw [sumMap_mul_const, sumMap_prodNat n f d, Nat.pow_succ, Nat.mul_comm]

/-! ## Section 2: Strong-Product Cycles `C_n^{⊠d}` and Independent Sets -/

def leeDist (n : Nat) (a b : Fin n) : Nat :=
  min ((a.val + n - b.val) % n) ((b.val + n - a.val) % n)

def cycleClose (n : Nat) (a b : Fin n) : Bool :=
  decide (leeDist n a b ≤ 1)

def strongClose (n : Nat) : {d : Nat} → Vec (Fin n) d → Vec (Fin n) d → Bool
  | 0, _, _ => true
  | _ + 1, (a, as), (b, bs) => cycleClose n a b && strongClose n as bs

theorem leeDist_self (n : Nat) (a : Fin n) : leeDist n a a = 0 := by
  unfold leeDist
  have h : (a.val + n - a.val) % n = 0 := by
    have heq : a.val + n - a.val = n := by omega
    rw [heq, Nat.mod_self]
  simp [h]

theorem leeDist_symm (n : Nat) (a b : Fin n) : leeDist n a b = leeDist n b a :=
  Nat.min_comm _ _

theorem cycleClose_refl (n : Nat) (a : Fin n) : cycleClose n a a = true := by
  simp [cycleClose, leeDist_self]

theorem cycleClose_symm (n : Nat) (a b : Fin n) : cycleClose n a b = cycleClose n b a := by
  simp [cycleClose, leeDist_symm]

theorem strongClose_symm (n : Nat) :
    {d : Nat} → ∀ u v : Vec (Fin n) d, strongClose n u v = strongClose n v u
  | 0, _, _ => rfl
  | _ + 1, (a, as), (b, bs) => by simp [strongClose, cycleClose_symm, strongClose_symm n as bs]

def zAdd (n : Nat) (hn : 0 < n) (a b : Fin n) : Fin n :=
  ⟨(a.val + b.val) % n, Nat.mod_lt _ hn⟩

def zSub (n : Nat) (hn : 0 < n) (a b : Fin n) : Fin n :=
  ⟨(a.val + n - b.val) % n, Nat.mod_lt _ hn⟩

def vecAdd (n : Nat) (hn : 0 < n) : {d : Nat} → Vec (Fin n) d → Vec (Fin n) d → Vec (Fin n) d
  | 0, _, _ => PUnit.unit
  | _ + 1, (a, as), (b, bs) => (zAdd n hn a b, vecAdd n hn as bs)

def vecSub (n : Nat) (hn : 0 < n) : {d : Nat} → Vec (Fin n) d → Vec (Fin n) d → Vec (Fin n) d
  | 0, _, _ => PUnit.unit
  | _ + 1, (a, as), (b, bs) => (zSub n hn a b, vecSub n hn as bs)

def vecZero (n : Nat) (hn : 0 < n) : (d : Nat) → Vec (Fin n) d
  | 0 => PUnit.unit
  | d + 1 => (⟨0, hn⟩, vecZero n hn d)

theorem zAdd_zSub (n : Nat) (hn : 0 < n) (a b : Fin n) : zAdd n hn (zSub n hn a b) b = a := by
  apply Fin.ext
  unfold zAdd zSub; simp only
  have h1 : ((a.val + n - b.val) % n + b.val) % n = (a.val + n - b.val + b.val) % n := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  rw [h1]
  have h : a.val + n - b.val + b.val = a.val + n := by omega
  rw [h, Nat.add_mod_right, Nat.mod_eq_of_lt a.isLt]

theorem zSub_zAdd (n : Nat) (hn : 0 < n) (a b : Fin n) : zSub n hn (zAdd n hn a b) b = a := by
  apply Fin.ext
  unfold zAdd zSub; simp only
  have h1 : (a.val + b.val) % n + n - b.val = (a.val + b.val) % n + (n - b.val) := by omega
  rw [h1, show ((a.val + b.val) % n + (n - b.val)) % n = (a.val + b.val + (n - b.val)) % n by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]]
  have h2 : a.val + b.val + (n - b.val) = a.val + n := by omega
  rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt a.isLt]

theorem zSub_self (n : Nat) (hn : 0 < n) (a : Fin n) : zSub n hn a a = ⟨0, hn⟩ := by
  apply Fin.ext
  unfold zSub; simp only
  have h : a.val + n - a.val = n := by omega
  rw [h, Nat.mod_self]

private theorem sub_mod_zSub (n : Nat) (hn : 0 < n) (t x y : Fin n) :
    ((zSub n hn x t).val + n - (zSub n hn y t).val) % n = (x.val + n - y.val) % n := by
  unfold zSub; simp only
  have hx := x.isLt; have hy := y.isLt; have ht := t.isLt
  have hxt : (x.val + n - t.val) % n < n := Nat.mod_lt _ hn
  have hyt : (y.val + n - t.val) % n < n := Nat.mod_lt _ hn
  -- Lift to Int where subtraction is unconditional!
  have hI : ((((x.val + n - t.val) % n + n - (y.val + n - t.val) % n) % n : Nat) : Int) =
      (((x.val + n - y.val) % n : Nat) : Int) := by
    rw [Int.natCast_emod, Int.natCast_emod]
    rw [Int.natCast_sub (by omega), Int.natCast_add, Int.natCast_emod, Int.natCast_emod]
    rw [Int.sub_emod, Int.add_emod_right, Int.emod_emod, Int.emod_emod, ← Int.sub_emod]
    have hdx : ((x.val + n - t.val : Nat) : Int) - ((y.val + n - t.val : Nat) : Int) =
        ((x.val + n - y.val : Nat) : Int) - (n : Int) := by omega
    rw [hdx]
    have hsub : (((x.val + n - y.val : Nat) : Int) - (n : Int)) % (n : Int) =
        ((x.val + n - y.val : Nat) : Int) % (n : Int) := by
      have : ((x.val + n - y.val : Nat) : Int) - (n : Int) =
          ((x.val + n - y.val : Nat) : Int) + (n : Int) * (-1) := by omega
      rw [this, Int.add_mul_emod_self_left]
    exact hsub
  omega

theorem cycleClose_zSub (n : Nat) (hn : 0 < n) (t a b : Fin n) :
    cycleClose n (zSub n hn a t) (zSub n hn b t) = cycleClose n a b := by
  simp [cycleClose, leeDist, sub_mod_zSub n hn t a b, sub_mod_zSub n hn t b a]

theorem strongClose_vecSub (n : Nat) (hn : 0 < n) :
    {d : Nat} → ∀ (t u v : Vec (Fin n) d),
      strongClose n (vecSub n hn u t) (vecSub n hn v t) = strongClose n u v
  | 0, _, _, _ => rfl
  | _ + 1, (t, ts), (u, us), (v, vs) => by
    simp [strongClose, vecSub, cycleClose_zSub, strongClose_vecSub n hn ts us vs]

theorem vecSub_vecAdd (n : Nat) (hn : 0 < n) :
    {d : Nat} → ∀ u t : Vec (Fin n) d, vecSub n hn (vecAdd n hn u t) t = u
  | 0, PUnit.unit, PUnit.unit => rfl
  | _ + 1, (u, us), (t, ts) => by simp [vecSub, vecAdd, zSub_zAdd, vecSub_vecAdd n hn us ts]

theorem vecAdd_vecSub (n : Nat) (hn : 0 < n) :
    {d : Nat} → ∀ u t : Vec (Fin n) d, vecAdd n hn (vecSub n hn u t) t = u
  | 0, PUnit.unit, PUnit.unit => rfl
  | _ + 1, (u, us), (t, ts) => by simp [vecSub, vecAdd, zAdd_zSub, vecAdd_vecSub n hn us ts]

theorem vecSub_self (n : Nat) (hn : 0 < n) :
    {d : Nat} → ∀ u : Vec (Fin n) d, vecSub n hn u u = vecZero n hn d
  | 0, PUnit.unit => rfl
  | _ + 1, (u, us) => by simp [vecSub, vecZero, zSub_self, vecSub_self n hn us]

/-- Independent set in `C_n^{⊠d}`: no two distinct vertices are `strongClose`. -/
def IsIndepSet (n d : Nat) (S : Vec (Fin n) d → Bool) : Prop :=
  ∀ u v : Vec (Fin n) d, S u = true → S v = true → strongClose n u v = true → u = v

def closedNbrInterCard (n d : Nat) (S : Vec (Fin n) d → Bool) (v : Vec (Fin n) d) : Nat :=
  countFilter (allVec n d) (fun w => strongClose n v w && S w)

/-! ## Section 3: Part A — Exact Neutral-Flip Theorem `N_0(d) = 5^d - 3^d` on `C_7^{⊠d}` -/

def i0_7 (x : Fin 7) : Bool := x.val == 0 || x.val == 2 || x.val == 4
def m2_7_coord (x : Fin 7) : Bool := x.val == 1 || x.val == 3
def neutral7_coord (x : Fin 7) : Bool :=
  x.val == 0 || x.val == 2 || x.val == 4 || x.val == 5 || x.val == 6

def I0_7 (d : Nat) : Vec (Fin 7) d → Bool := allCoord i0_7
def m2_7 : {d : Nat} → Vec (Fin 7) d → Nat
  | 0, _ => 0
  | _ + 1, (x, xs) => (if m2_7_coord x then 1 else 0) + m2_7 xs

/-- Neutral single-vertex flip against `I0_7`: `v ∉ I0_7` and `|N[v] ∩ I0_7| = 1`. -/
def IsNeutralFlip_7 (d : Nat) (v : Vec (Fin 7) d) : Bool :=
  !I0_7 d v && decide (closedNbrInterCard 7 d (I0_7 d) v = 1)

def neutralFlipCount_7 (d : Nat) : Nat :=
  countFilter (allVec 7 d) (IsNeutralFlip_7 d)

theorem countFin_i0_7 : countFin 7 i0_7 = 3 := by decide
theorem countFin_neutral7 : countFin 7 neutral7_coord = 5 := by decide
theorem countFin_m2_7 : countFin 7 m2_7_coord = 2 := by decide

theorem i0_7_indep_1d :
    ∀ a b : Fin 7, i0_7 a = true → i0_7 b = true → cycleClose 7 a b = true → a = b := by decide

theorem coordCloseCount_7_eq (x : Fin 7) :
    countFin 7 (fun y => cycleClose 7 x y && i0_7 y) = if m2_7_coord x then 2 else 1 := by
  revert x; decide

theorem m2_7_coord_eq_false_iff_neutral7 (x : Fin 7) :
    m2_7_coord x = false ↔ neutral7_coord x = true := by revert x; decide

theorem i0_7_sub_neutral7 (x : Fin 7) : i0_7 x = true → neutral7_coord x = true := by
  revert x; decide

theorem I0_7_isIndep (d : Nat) : IsIndepSet 7 d (I0_7 d) := by
  intro u v hu hv hcl
  induction d with
  | zero => rcases u with ⟨⟩; rcases v with ⟨⟩; rfl
  | succ _ ih =>
    rcases u with ⟨a, as⟩; rcases v with ⟨b, bs⟩
    simp only [I0_7, allCoord, Bool.and_eq_true] at hu hv
    simp only [strongClose, Bool.and_eq_true] at hcl
    have hab : a = b := i0_7_indep_1d a b hu.1 hv.1 hcl.1
    have hbs : as = bs := ih as bs hu.2 hv.2 hcl.2
    subst hab; subst hbs; rfl

theorem card_I0_7 (d : Nat) : countFilter (allVec 7 d) (I0_7 d) = 3 ^ d := by
  unfold I0_7; rw [count_allCoord, countFin_i0_7]

/-- Exact multiplicativity: `|N[v] ∩ I_0(d)| = 2^{m_2(v)}` for ALL `d : Nat` and ALL `v ∈ Z_7^d`. -/
theorem closedNbrInterCard_I0_7 (d : Nat) (v : Vec (Fin 7) d) :
    closedNbrInterCard 7 d (I0_7 d) v = 2 ^ m2_7 v := by
  induction d with
  | zero =>
    rcases v with ⟨⟩
    simp [closedNbrInterCard, allVec, countFilter, strongClose, I0_7, allCoord, m2_7]
  | succ d ih =>
    rcases v with ⟨a, as⟩
    unfold closedNbrInterCard allVec
    rw [countFilter_flatMap]
    have hinner : ∀ b : Fin 7,
        countFilter ((allVec 7 d).map fun bs => (b, bs))
          (fun w : Vec (Fin 7) (d + 1) => strongClose 7 (d := d + 1) (a, as) w && I0_7 (d + 1) w) =
          (if (cycleClose 7 a b && i0_7 b) then 1 else 0) *
            closedNbrInterCard 7 d (I0_7 d) as := by
      intro b
      rw [countFilter_map]
      have hrw : (fun bs : Vec (Fin 7) d => strongClose 7 (d := d + 1) (a, as) (b, bs) && I0_7 (d + 1) (b, bs)) =
          (fun bs => (cycleClose 7 a b && i0_7 b) && (strongClose 7 as bs && I0_7 d bs)) := by
        funext bs; simp only [strongClose, I0_7, allCoord]
        cases cycleClose 7 a b <;> cases i0_7 b <;> cases strongClose 7 as bs <;> cases allCoord i0_7 bs <;> rfl
      rw [hrw]
      cases hb : (cycleClose 7 a b && i0_7 b)
      · simp [countFilter]
      · simp; rfl
    simp only [hinner]
    have hsum : sumMap (allFin 7) (fun b => if (cycleClose 7 a b && i0_7 b) then 1 else 0) =
        countFin 7 (fun b => cycleClose 7 a b && i0_7 b) := sumMap_ite_eq_countFilter _ _
    have hmul := sumMap_mul_const (allFin 7)
      (fun b => if (cycleClose 7 a b && i0_7 b) then 1 else 0) (closedNbrInterCard 7 d (I0_7 d) as)
    rw [hmul, hsum, coordCloseCount_7_eq a, ih as]
    have hm2_eq : m2_7 (d := d + 1) (a, as) = (if m2_7_coord a then 1 else 0) + m2_7 as := rfl
    rw [hm2_eq]
    cases m2_7_coord a
    · simp
    · simp [Nat.pow_add, Nat.pow_one]

theorem m2_7_eq_zero_iff_neutral7 {d : Nat} (v : Vec (Fin 7) d) :
    m2_7 v = 0 ↔ allCoord neutral7_coord v = true := by
  induction d with
  | zero => rcases v with ⟨⟩; simp [m2_7, allCoord]
  | succ _ ih =>
    rcases v with ⟨x, xs⟩
    simp only [m2_7, allCoord, Bool.and_eq_true]
    rw [← m2_7_coord_eq_false_iff_neutral7 x, ← ih xs]
    cases m2_7_coord x <;> simp

theorem two_pow_eq_one_iff (k : Nat) : 2 ^ k = 1 ↔ k = 0 := by
  constructor
  · intro h
    cases k with
    | zero => rfl
    | succ m =>
      have : 2 ≤ 2 ^ (m + 1) := by
        calc 2 = 2 * 1 := by omega
          _ ≤ 2 * 2 ^ m := Nat.mul_le_mul_left 2 (Nat.one_le_pow m 2 (by omega))
          _ = 2 ^ (m + 1) := by rw [Nat.pow_succ, Nat.mul_comm]
      omega
  · rintro rfl; rfl

theorem isNeutralFlip_7_eq (d : Nat) (v : Vec (Fin 7) d) :
    IsNeutralFlip_7 d v = (allCoord neutral7_coord v && !I0_7 d v) := by
  unfold IsNeutralFlip_7
  rw [closedNbrInterCard_I0_7, Bool.and_comm]
  congr 1
  apply Bool.eq_iff_iff.mpr
  simp [m2_7_eq_zero_iff_neutral7]

/-- **Main Theorem 1:** For ALL `d : Nat`, `N_0(d) = 5^d - 3^d` on `C_7^{⊠d}`. -/
theorem N0_7_eq (d : Nat) : neutralFlipCount_7 d = 5 ^ d - 3 ^ d := by
  unfold neutralFlipCount_7
  rw [countFilter_congr (fun v _ => isNeutralFlip_7_eq d v)]
  unfold I0_7
  rw [count_allCoord_diff 7 neutral7_coord i0_7 d (fun x hx => i0_7_sub_neutral7 x hx)]
  rw [countFin_neutral7, countFin_i0_7]

/-- Zero-energy swap theorem: every neutral flip `v` has a UNIQUE conflict `w ∈ N[v] ∩ I0_7`,
    and `(I0_7 \ {w}) ∪ {v}` is an independent set of exact size `3^d`. -/
theorem neutralFlip_7_swap (d : Nat) (v : Vec (Fin 7) d) (hv : IsNeutralFlip_7 d v = true) :
    ∃ w : Vec (Fin 7) d,
      I0_7 d w = true ∧
      strongClose 7 v w = true ∧
      (∀ u : Vec (Fin 7) d, I0_7 d u = true → strongClose 7 v u = true → u = w) ∧
      IsIndepSet 7 d (fun x => (I0_7 d x && decide (x ≠ w)) || decide (x = v)) ∧
      countFilter (allVec 7 d) (fun x => (I0_7 d x && decide (x ≠ w)) || decide (x = v)) = 3 ^ d := by
  unfold IsNeutralFlip_7 at hv
  simp only [Bool.and_eq_true, Bool.not_eq_true', decide_eq_true_eq] at hv
  have ⟨hv_not, h1⟩ := hv
  rcases (countFilter_eq_one_iff (allVec_nodup 7 d)).mp h1 with ⟨w, _, hw_cond, hw_uniq⟩
  simp only [Bool.and_eq_true] at hw_cond
  refine ⟨w, hw_cond.2, hw_cond.1, ?_, ?_, ?_⟩
  · intro u hu hcl
    exact hw_uniq u (allVec_mem 7 u) (Bool.and_eq_true _ _ |>.mpr ⟨hcl, hu⟩)
  · intro x y hx hy hxy
    simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq] at hx hy
    rcases hx with ⟨hIx, hxw⟩ | rfl
    · rcases hy with ⟨hIy, hyw⟩ | rfl
      · exact I0_7_isIndep d x y hIx hIy hxy
      · rw [strongClose_symm] at hxy
        exact absurd (hw_uniq x (allVec_mem 7 x) (Bool.and_eq_true _ _ |>.mpr ⟨hxy, hIx⟩)) hxw
    · rcases hy with ⟨hIy, hyw⟩ | rfl
      · exact absurd (hw_uniq y (allVec_mem 7 y) (Bool.and_eq_true _ _ |>.mpr ⟨hxy, hIy⟩)) hyw
      · rfl
  · have hdisj_add : ∀ l : List (Vec (Fin 7) d),
        countFilter l (fun x => (I0_7 d x && decide (x ≠ w)) || decide (x = v)) =
          countFilter l (fun x => I0_7 d x && decide (x ≠ w)) +
            countFilter l (fun x => decide (x = v)) := by
      intro l
      induction l with
      | nil => rfl
      | cons a rest ih =>
        rw [countFilter_cons, countFilter_cons, countFilter_cons]
        by_cases hav : a = v
        · subst hav
          simp only [hv_not, Bool.false_and, Bool.false_or, decide_true, ite_true, ih,
            Bool.false_eq_true, ite_false, Nat.zero_add]
          omega
        · by_cases hIw : (I0_7 d a && decide (a ≠ w)) = true
          · simp only [hav, decide_false, Bool.or_false, hIw, ite_true, Bool.false_eq_true, ite_false, ih]
            omega
          · have hIf : (I0_7 d a && decide (a ≠ w)) = false := by
              cases h : (I0_7 d a && decide (a ≠ w)) <;> simp_all
            simp only [hav, decide_false, Bool.or_false, hIf, Bool.false_eq_true, ite_false, ih]
            omega
    have hcard_w : countFilter (allVec 7 d) (fun x => I0_7 d x && decide (x = w)) = 1 :=
      (countFilter_eq_one_iff (allVec_nodup 7 d)).mpr
        ⟨w, allVec_mem 7 w, by simp [hw_cond.2], fun y _ hy =>
          by simp only [Bool.and_eq_true, decide_eq_true_eq] at hy; exact hy.2⟩
    have hcard_v : countFilter (allVec 7 d) (fun x => decide (x = v)) = 1 :=
      (countFilter_eq_one_iff (allVec_nodup 7 d)).mpr
        ⟨v, allVec_mem 7 v, by simp, fun _ _ hy => of_decide_eq_true hy⟩
    have hsp := countFilter_split (allVec 7 d) (I0_7 d) (fun x => decide (x = w))
    have hnot : (fun x => I0_7 d x && !decide (x = w)) = (fun x => I0_7 d x && decide (x ≠ w)) := by
      funext x; by_cases h : x = w <;> simp [h]
    rw [hnot, hcard_w, card_I0_7] at hsp
    have hpos : 1 ≤ 3 ^ d := Nat.one_le_pow d 3 (by omega)
    rw [hdisj_add, hcard_v]; omega

/-- Exact `N_0(d) = 5^d - 3^d` table for `d = 1..7`. -/
theorem N0_7_table :
    (neutralFlipCount_7 1, neutralFlipCount_7 2, neutralFlipCount_7 3,
     neutralFlipCount_7 4, neutralFlipCount_7 5, neutralFlipCount_7 6,
     neutralFlipCount_7 7) = (2, 16, 98, 544, 2882, 14896, 75938) := by
  simp only [N0_7_eq]

/-- For all `d ≥ 2`, zero-energy neutral flips strictly outnumber `|I_0(d)| = 3^d`. -/
theorem N0_7_gt_ground_of_ge2 (d : Nat) (hd : 2 ≤ d) : 3 ^ d < neutralFlipCount_7 d := by
  rw [N0_7_eq]
  suffices h : 2 * 3 ^ d < 5 ^ d by omega
  induction d with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 1
    · subst hk; decide
    · have hih := ih (by omega)
      have hpos : 0 < 2 * 3 ^ k := by have := Nat.one_le_pow k 3 (by omega); omega
      calc 2 * 3 ^ (k + 1) = 3 * (2 * 3 ^ k) := by rw [Nat.pow_succ]; omega
        _ < 5 * (2 * 3 ^ k) := Nat.mul_lt_mul_of_pos_right (by omega) hpos
        _ < 5 * 5 ^ k := Nat.mul_lt_mul_of_pos_left hih (by omega)
        _ = 5 ^ (k + 1) := by rw [Nat.pow_succ, Nat.mul_comm]

theorem N0_7_d7_ratio_gt_34 : 34 * 3 ^ 7 < neutralFlipCount_7 7 := by
  rw [N0_7_eq]; decide

/-- Exact double-counting check: `∑_{v ∈ Z_7^d} |N[v] ∩ I_0(d)| = 9^d = 3^d * 3^d`. -/
theorem sum_closedNbrInterCard_I0_7 (d : Nat) :
    sumMap (allVec 7 d) (closedNbrInterCard 7 d (I0_7 d)) = 9 ^ d := by
  have hpow : ∀ {k : Nat} (v : Vec (Fin 7) k),
      2 ^ m2_7 v = prodNat (fun x => if m2_7_coord x then 2 else 1) v := by
    intro k; induction k with
    | zero => intro _; rfl
    | succ k ih =>
      intro ⟨x, xs⟩
      have h1 : m2_7 (d := k + 1) (x, xs) = (if m2_7_coord x then 1 else 0) + m2_7 xs := rfl
      have h2 : prodNat (fun x => if m2_7_coord x then 2 else 1) (d := k + 1) (x, xs) =
          (if m2_7_coord x then 2 else 1) * prodNat (fun x => if m2_7_coord x then 2 else 1) xs := rfl
      rw [h1, h2, ← ih xs]
      cases m2_7_coord x <;> simp [Nat.pow_add, Nat.pow_one]
  have heq : ∀ v, closedNbrInterCard 7 d (I0_7 d) v = prodNat (fun x => if m2_7_coord x then 2 else 1) v :=
    fun v => by rw [closedNbrInterCard_I0_7, hpow]
  rw [sumMap_congr fun v _ => heq v]
  rw [sumMap_prodNat]
  have hbase : sumMap (allFin 7) (fun x => if m2_7_coord x then 2 else 1) = 9 := by decide
  rw [hbase]

def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

def countM2Stratum_7 (d k : Nat) : Nat :=
  countFilter (allVec 7 d) (fun v => decide (m2_7 v = k))

private theorem binom_eq_zero_of_lt {n k : Nat} (h : n < k) : binom n k = 0 := by
  induction n generalizing k with
  | zero => cases k with | zero => omega | succ _ => rfl
  | succ m ih =>
    cases k with
    | zero => omega
    | succ j =>
      unfold binom
      rw [ih (show m < j by omega), ih (show m < j + 1 by omega)]

/-- Exact `m_2`-stratum count: `|{v ∈ Z_7^d : m_2(v) = k}| = C(d, k) * 2^k * 5^(d-k)`. -/
theorem countM2Stratum_7_eq (d k : Nat) :
    countM2Stratum_7 d k = binom d k * 2 ^ k * 5 ^ (d - k) := by
  induction d generalizing k with
  | zero =>
    cases k <;> simp [countM2Stratum_7, allVec, countFilter, m2_7, binom]
  | succ d ih =>
    unfold countM2Stratum_7 allVec
    rw [countFilter_flatMap]
    have hinner : ∀ x : Fin 7,
        countFilter ((allVec 7 d).map fun xs => (x, xs)) (fun v : Vec (Fin 7) (d + 1) => decide (m2_7 v = k)) =
          if m2_7_coord x then
            (if k = 0 then 0 else countM2Stratum_7 d (k - 1))
          else
            countM2Stratum_7 d k := by
      intro x; rw [countFilter_map]
      cases hx : m2_7_coord x
      · simp [m2_7, hx]; rfl
      · simp only [ite_true, m2_7]
        cases k with
        | zero =>
          simp only [ite_true]
          have hnil : ∀ l : List (Vec (Fin 7) d),
              countFilter l (fun xs => decide ((if m2_7_coord x = true then 1 else 0) + m2_7 xs = 0)) = 0 := by
            intro l; induction l with
            | nil => rfl
            | cons _ _ ihr =>
              rw [countFilter_cons, ihr]
              simp [hx]
          exact hnil _
        | succ m =>
          have hne : m + 1 ≠ 0 := Nat.succ_ne_zero m
          simp only [hne, ite_false, Nat.add_sub_cancel]
          unfold countM2Stratum_7
          refine countFilter_congr fun xs _ => ?_
          apply Bool.eq_iff_iff.mpr
          simp only [hx, ite_true, decide_eq_true_eq]; omega
    simp only [hinner]
    have hsplit : ∀ (l : List (Fin 7)) (a b : Nat),
        sumMap l (fun x => if m2_7_coord x then a else b) =
          countFilter l m2_7_coord * a + countFilter l (fun x => !m2_7_coord x) * b := by
      intro l a b; induction l with
      | nil => simp [sumMap, countFilter]
      | cons x _ ihr =>
        rw [sumMap, countFilter_cons, countFilter_cons]
        cases m2_7_coord x <;> simp [ihr, Nat.add_mul] <;> omega
    rw [hsplit]
    have hc1 : countFilter (allFin 7) m2_7_coord = 2 := countFin_m2_7
    have hc2 : countFilter (allFin 7) (fun x => !m2_7_coord x) = 5 := by
      have htot := countFilter_add_not (allFin 7) m2_7_coord
      have hl7 : (allFin 7).length = 7 := allFin_length 7
      rw [hc1, hl7] at htot; omega
    rw [hc1, hc2]
    cases k with
    | zero =>
      simp only [ite_true, Nat.mul_zero, Nat.zero_add, binom, Nat.pow_zero, Nat.mul_one,
        Nat.sub_zero, Nat.one_mul, ih 0]
      rw [Nat.pow_succ, Nat.mul_comm]
    | succ m =>
      have hne : m + 1 ≠ 0 := Nat.succ_ne_zero m
      simp only [hne, ite_false, Nat.add_sub_cancel, binom, ih m, ih (m + 1)]
      by_cases hlt : m < d
      · have hs1 : d + 1 - (m + 1) = d - m := by omega
        have hs2 : d - m = (d - (m + 1)) + 1 := by omega
        rw [hs1, hs2, Nat.pow_succ 5 (d - (m + 1)), Nat.pow_succ 2 m]
        calc 2 * (binom d m * 2 ^ m * (5 ^ (d - (m + 1)) * 5)) +
             5 * (binom d (m + 1) * (2 ^ m * 2) * 5 ^ (d - (m + 1)))
            = binom d m * (2 ^ m * 2) * (5 ^ (d - (m + 1)) * 5) +
              binom d (m + 1) * (2 ^ m * 2) * (5 ^ (d - (m + 1)) * 5) := by
                congr 1 <;> simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
          _ = (binom d m + binom d (m + 1)) * (2 ^ m * 2) * (5 ^ (d - (m + 1)) * 5) := by
                rw [Nat.add_mul, Nat.add_mul]
      · by_cases heq : m = d
        · subst heq
          have hb0 : binom m (m + 1) = 0 := binom_eq_zero_of_lt (by omega)
          simp only [hb0, Nat.zero_mul, Nat.mul_zero, Nat.add_zero, Nat.sub_self, Nat.pow_zero,
            Nat.mul_one, Nat.pow_succ]
          simp only [Nat.mul_left_comm, Nat.mul_comm]
        · rw [binom_eq_zero_of_lt (by omega), binom_eq_zero_of_lt (by omega)]
          simp

/-! ### Exact `C_5^{⊠d}` Neutral-Flip Calibration (`N_0(d) = 4^d - 2^d`) -/

def i0_5 (x : Fin 5) : Bool := x.val == 0 || x.val == 2
def m2_5_coord (x : Fin 5) : Bool := x.val == 1
def neutral5_coord (x : Fin 5) : Bool := x.val == 0 || x.val == 2 || x.val == 3 || x.val == 4

def I0_5 (d : Nat) : Vec (Fin 5) d → Bool := allCoord i0_5
def m2_5 : {d : Nat} → Vec (Fin 5) d → Nat
  | 0, _ => 0
  | _ + 1, (x, xs) => (if m2_5_coord x then 1 else 0) + m2_5 xs

def IsNeutralFlip_5 (d : Nat) (v : Vec (Fin 5) d) : Bool :=
  !I0_5 d v && decide (closedNbrInterCard 5 d (I0_5 d) v = 1)

def neutralFlipCount_5 (d : Nat) : Nat :=
  countFilter (allVec 5 d) (IsNeutralFlip_5 d)

theorem countFin_i0_5 : countFin 5 i0_5 = 2 := by decide
theorem countFin_neutral5 : countFin 5 neutral5_coord = 4 := by decide
theorem coordCloseCount_5_eq (x : Fin 5) :
    countFin 5 (fun y => cycleClose 5 x y && i0_5 y) = if m2_5_coord x then 2 else 1 := by
  revert x; decide
theorem m2_5_coord_eq_false_iff_neutral5 (x : Fin 5) :
    m2_5_coord x = false ↔ neutral5_coord x = true := by revert x; decide
theorem i0_5_sub_neutral5 (x : Fin 5) : i0_5 x = true → neutral5_coord x = true := by
  revert x; decide

theorem closedNbrInterCard_I0_5 (d : Nat) (v : Vec (Fin 5) d) :
    closedNbrInterCard 5 d (I0_5 d) v = 2 ^ m2_5 v := by
  induction d with
  | zero =>
    rcases v with ⟨⟩
    simp [closedNbrInterCard, allVec, countFilter, strongClose, I0_5, allCoord, m2_5]
  | succ d ih =>
    rcases v with ⟨a, as⟩
    unfold closedNbrInterCard allVec
    rw [countFilter_flatMap]
    have hinner : ∀ b : Fin 5,
        countFilter ((allVec 5 d).map fun bs => (b, bs))
          (fun w : Vec (Fin 5) (d + 1) => strongClose 5 (d := d + 1) (a, as) w && I0_5 (d + 1) w) =
          (if (cycleClose 5 a b && i0_5 b) then 1 else 0) *
            closedNbrInterCard 5 d (I0_5 d) as := by
      intro b; rw [countFilter_map]
      have hrw : (fun bs : Vec (Fin 5) d => strongClose 5 (d := d + 1) (a, as) (b, bs) && I0_5 (d + 1) (b, bs)) =
          (fun bs => (cycleClose 5 a b && i0_5 b) && (strongClose 5 as bs && I0_5 d bs)) := by
        funext bs; simp only [strongClose, I0_5, allCoord]
        cases cycleClose 5 a b <;> cases i0_5 b <;> cases strongClose 5 as bs <;> cases allCoord i0_5 bs <;> rfl
      rw [hrw]
      cases (cycleClose 5 a b && i0_5 b)
      · simp [countFilter]
      · simp; rfl
    simp only [hinner]
    have hsum : sumMap (allFin 5) (fun b => if (cycleClose 5 a b && i0_5 b) then 1 else 0) =
        countFin 5 (fun b => cycleClose 5 a b && i0_5 b) := sumMap_ite_eq_countFilter _ _
    have hmul := sumMap_mul_const (allFin 5)
      (fun b => if (cycleClose 5 a b && i0_5 b) then 1 else 0) (closedNbrInterCard 5 d (I0_5 d) as)
    rw [hmul, hsum, coordCloseCount_5_eq a, ih as]
    have hm2_eq : m2_5 (d := d + 1) (a, as) = (if m2_5_coord a then 1 else 0) + m2_5 as := rfl
    rw [hm2_eq]
    cases m2_5_coord a
    · simp
    · simp [Nat.pow_add, Nat.pow_one]

theorem m2_5_eq_zero_iff_neutral5 {d : Nat} (v : Vec (Fin 5) d) :
    m2_5 v = 0 ↔ allCoord neutral5_coord v = true := by
  induction d with
  | zero => rcases v with ⟨⟩; simp [m2_5, allCoord]
  | succ _ ih =>
    rcases v with ⟨x, xs⟩
    simp only [m2_5, allCoord, Bool.and_eq_true]
    rw [← m2_5_coord_eq_false_iff_neutral5 x, ← ih xs]
    cases m2_5_coord x <;> simp

theorem isNeutralFlip_5_eq (d : Nat) (v : Vec (Fin 5) d) :
    IsNeutralFlip_5 d v = (allCoord neutral5_coord v && !I0_5 d v) := by
  unfold IsNeutralFlip_5
  rw [closedNbrInterCard_I0_5, Bool.and_comm]
  congr 1; apply Bool.eq_iff_iff.mpr
  simp [m2_5_eq_zero_iff_neutral5]

/-- Exact `C_5^{⊠d}` Neutral-Flip Theorem: for ALL `d : Nat`, `N_0(d) = 4^d - 2^d`. -/
theorem N0_5_eq (d : Nat) : neutralFlipCount_5 d = 4 ^ d - 2 ^ d := by
  unfold neutralFlipCount_5
  rw [countFilter_congr (fun v _ => isNeutralFlip_5_eq d v)]
  unfold I0_5
  rw [count_allCoord_diff 5 neutral5_coord i0_5 d (fun x hx => i0_5_sub_neutral5 x hx)]
  rw [countFin_neutral5, countFin_i0_5]

theorem N0_5_table :
    (neutralFlipCount_5 1, neutralFlipCount_5 2, neutralFlipCount_5 3,
     neutralFlipCount_5 4, neutralFlipCount_5 5) = (2, 12, 56, 240, 992) := by
  simp only [N0_5_eq]

/-! ## Section 4: Part B — Exact Ursell Functions & Mayer-Series Identities (`k = 1..4`) -/

def bInt (b : Bool) : Int := if b then 1 else 0

def ursell2 (b01 : Bool) : Int := if b01 then -1 else 0

def conn3 (b01 b02 b12 : Bool) : Bool :=
  (b01 && b02) || (b01 && b12) || (b02 && b12)

/-- Exact Ursell function `φ^T(H) = ∑_{F ⊆ H connected} (-1)^{|F|}` on 3 vertices. -/
def ursell3 (b01 b02 b12 : Bool) : Int :=
  if b01 && b02 && b12 then 2 else if conn3 b01 b02 b12 then 1 else 0

/-- Exact connectivity check for a 4-vertex graph with 6 edge Booleans (7 bipartition cuts). -/
def conn4 (e01 e02 e03 e12 e13 e23 : Bool) : Bool :=
  (e01 || e02 || e03) &&
  (e01 || e12 || e13) &&
  (e02 || e12 || e23) &&
  (e03 || e13 || e23) &&
  (e02 || e03 || e12 || e13) &&
  (e01 || e03 || e12 || e23) &&
  (e01 || e02 || e13 || e23)

/-- Exact equivalence between `conn4` and 3-round BFS reachability on all 64 4-vertex graphs. -/
theorem conn4_iff_bfs (e01 e02 e03 e12 e13 e23 : Bool) :
    conn4 e01 e02 e03 e12 e13 e23 =
      (let r1 := e01 || (e02 && e12) || (e03 && e13)
       let r2 := e02 || (e01 && e12) || (e03 && e23)
       let r3 := e03 || (e01 && e13) || (e02 && e23)
       let s1 := r1 || (r2 && e12) || (r3 && e13)
       let s2 := r2 || (r1 && e12) || (r3 && e23)
       let s3 := r3 || (r1 && e13) || (r2 && e23)
       let t1 := s1 || (s2 && e12) || (s3 && e13)
       let t2 := s2 || (s1 && e12) || (s3 && e23)
       let t3 := s3 || (s1 && e13) || (s2 && e23)
       t1 && t2 && t3) := by
  revert e01 e02 e03 e12 e13 e23; decide

/-- Exact closed form of `ursell4` (O(1) kernel evaluation; proved equal to `ursell4SubsetSum`). -/
def ursell4 (e01 e02 e03 e12 e13 e23 : Bool) : Int :=
  (1 - bInt e01) * (1 - bInt e02) * (1 - bInt e03) *
  (1 - bInt e12) * (1 - bInt e13) * (1 - bInt e23)
  - 1
  - (ursell2 e01 + ursell2 e02 + ursell2 e03 + ursell2 e12 + ursell2 e13 + ursell2 e23)
  - (ursell3 e01 e02 e12 + ursell3 e01 e03 e13 + ursell3 e02 e03 e23 + ursell3 e12 e13 e23)
  - (ursell2 e01 * ursell2 e23 + ursell2 e02 * ursell2 e13 + ursell2 e03 * ursell2 e12)

/-- Explicit alternating sum `∑_{F ⊆ H connected} (-1)^{|F|}` on 4 vertices over masks `0..63`. -/
private def u4MaskTerm (e01 e02 e03 e12 e13 e23 : Bool) (m : Nat) : Int :=
  let s01 := m.testBit 0
  let s02 := m.testBit 1
  let s03 := m.testBit 2
  let s12 := m.testBit 3
  let s13 := m.testBit 4
  let s23 := m.testBit 5
  let sub := (!s01 || e01) && (!s02 || e02) && (!s03 || e03) &&
             (!s12 || e12) && (!s13 || e13) && (!s23 || e23)
  if sub && conn4 s01 s02 s03 s12 s13 s23 then
    let cnt := (if s01 then 1 else 0) + (if s02 then 1 else 0) + (if s03 then 1 else 0) +
               (if s12 then 1 else 0) + (if s13 then 1 else 0) + (if s23 then 1 else 0)
    if cnt % 2 == 0 then 1 else -1
  else 0

private def u4MaskSum (e01 e02 e03 e12 e13 e23 : Bool) : Nat → Int
  | 0 => 0
  | n + 1 => u4MaskTerm e01 e02 e03 e12 e13 e23 n + u4MaskSum e01 e02 e03 e12 e13 e23 n

def ursell4SubsetSum (e01 e02 e03 e12 e13 e23 : Bool) : Int :=
  u4MaskSum e01 e02 e03 e12 e13 e23 64

/-- Exact equivalence between `ursell4` and the spanning connected-subgraph sum on all 64 graphs. -/
theorem ursell4_eq_subsetSum :
    ∀ e01 e02 e03 e12 e13 e23 : Bool,
      ursell4 e01 e02 e03 e12 e13 e23 = ursell4SubsetSum e01 e02 e03 e12 e13 e23 := by
  decide

theorem ursell3_eq_zero_of_not_conn :
    ∀ b01 b02 b12 : Bool, conn3 b01 b02 b12 = false → ursell3 b01 b02 b12 = 0 := by decide

/-- Fast exact closed-form check: `ursell4` agrees with the exact alternating sum over connected
    spanning subgraphs on ALL 64 Boolean 4-vertex graphs. -/
theorem ursell4_eq_zero_of_not_conn :
    ∀ e01 e02 e03 e12 e13 e23 : Bool,
      conn4 e01 e02 e03 e12 e13 e23 = false →
      ursell4 e01 e02 e03 e12 e13 e23 = 0 := by
  intro e01 e02 e03 e12 e13 e23
  cases e01 <;> cases e02 <;> cases e03 <;> cases e12 <;> cases e13 <;> cases e23 <;> decide

theorem indep_expand2 (b01 : Bool) : (1 - bInt b01) = 1 + ursell2 b01 := by
  cases b01 <;> decide

theorem indep_expand3 (b01 b02 b12 : Bool) :
    (1 - bInt b01) * (1 - bInt b02) * (1 - bInt b12) =
      1 + ursell2 b01 + ursell2 b02 + ursell2 b12 + ursell3 b01 b02 b12 := by
  cases b01 <;> cases b02 <;> cases b12 <;> decide

theorem indep_expand4 (e01 e02 e03 e12 e13 e23 : Bool) :
    (1 - bInt e01) * (1 - bInt e02) * (1 - bInt e03) *
      (1 - bInt e12) * (1 - bInt e13) * (1 - bInt e23) =
      1
      + (ursell2 e01 + ursell2 e02 + ursell2 e03 + ursell2 e12 + ursell2 e13 + ursell2 e23)
      + (ursell3 e01 e02 e12 + ursell3 e01 e03 e13 + ursell3 e02 e03 e23 + ursell3 e12 e13 e23)
      + (ursell2 e01 * ursell2 e23 + ursell2 e02 * ursell2 e13 + ursell2 e03 * ursell2 e12)
      + ursell4 e01 e02 e03 e12 e13 e23 := by
  unfold ursell4; omega

def factIndep2 {α : Type} (V : List α) (close : α → α → Bool) : Int :=
  sumMapInt V fun v0 => sumMapInt V fun v1 => (1 - bInt (close v0 v1))

def factIndep3 {α : Type} (V : List α) (close : α → α → Bool) : Int :=
  sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 =>
    (1 - bInt (close v0 v1)) * (1 - bInt (close v0 v2)) * (1 - bInt (close v1 v2))

def factIndep4 {α : Type} (V : List α) (close : α → α → Bool) : Int :=
  sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun v3 =>
    (1 - bInt (close v0 v1)) * (1 - bInt (close v0 v2)) * (1 - bInt (close v0 v3)) *
    (1 - bInt (close v1 v2)) * (1 - bInt (close v1 v3)) * (1 - bInt (close v2 v3))

def totalUrsell2 {α : Type} (V : List α) (close : α → α → Bool) : Int :=
  sumMapInt V fun v0 => sumMapInt V fun v1 => ursell2 (close v0 v1)

def totalUrsell3 {α : Type} (V : List α) (close : α → α → Bool) : Int :=
  sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 =>
    ursell3 (close v0 v1) (close v0 v2) (close v1 v2)

def totalUrsell4 {α : Type} (V : List α) (close : α → α → Bool) : Int :=
  sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun v3 =>
    ursell4 (close v0 v1) (close v0 v2) (close v0 v3)
            (close v1 v2) (close v1 v3) (close v2 v3)

/-- Exact finite-graph Mayer theorem (`k = 2`): `2*i_2 - i_1^2 = totalUrsell2`. -/
theorem mayer_eq_ursell2 {α : Type} (V : List α) (close : α → α → Bool) :
    factIndep2 V close - (V.length : Int) * (V.length : Int) = totalUrsell2 V close := by
  unfold factIndep2 totalUrsell2
  rw [sumMapInt_congr fun v0 _ => sumMapInt_congr fun v1 _ => indep_expand2 (close v0 v1)]
  simp only [sumMapInt_add, sumMapInt_const, Int.mul_one]
  omega

/-- Exact finite-graph Mayer theorem (`k = 3`): `6*i_3 - i_1^3 - 3*i_1*S_2 = totalUrsell3`. -/
theorem mayer_eq_ursell3 {α : Type} (V : List α) (close : α → α → Bool) :
    factIndep3 V close - (V.length : Int) ^ 3 - 3 * (V.length : Int) * totalUrsell2 V close =
      totalUrsell3 V close := by
  unfold factIndep3 totalUrsell3 totalUrsell2
  let N : Int := (V.length : Int)
  let S2 : Int := sumMapInt V fun v0 => sumMapInt V fun v1 => ursell2 (close v0 v1)
  rw [sumMapInt_congr fun _ _ => sumMapInt_congr fun _ _ => sumMapInt_congr fun _ _ => indep_expand3 _ _ _]
  simp only [sumMapInt_add]
  have hC : (sumMapInt V fun _ => sumMapInt V fun _ => sumMapInt V fun _ => (1 : Int)) = N ^ 3 := by
    simp only [sumMapInt_const]
    change N * (N * (N * 1)) = N ^ 3
    simp [Int.pow_succ, Int.pow_zero, Int.mul_assoc]
  have h01 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun _ => ursell2 (close v0 v1)) = N * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; rfl
  have h02 : (sumMapInt V fun v0 => sumMapInt V fun _ => sumMapInt V fun v2 => ursell2 (close v0 v2)) = N * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; rfl
  have h12 : (sumMapInt V fun _ => sumMapInt V fun v1 => sumMapInt V fun v2 => ursell2 (close v1 v2)) = N * S2 := by
    simp only [sumMapInt_const]; rfl
  rw [hC, h01, h02, h12]
  change N ^ 3 + N * S2 + N * S2 + N * S2 + _ - N ^ 3 - 3 * N * S2 = _
  have h3 : N * S2 + N * S2 + N * S2 = 3 * N * S2 := by
    have : 3 * N * S2 = (1 + 1 + 1) * (N * S2) := by rw [Int.mul_assoc]; rfl
    rw [this, Int.add_mul, Int.add_mul, Int.one_mul]
  omega

/-- Exact finite-graph Mayer theorem (`k = 4`):
    `24*i_4 - i_1^4 - 6*i_1^2*S_2 - 4*i_1*S_3 - 3*S_2^2 = totalUrsell4`. -/
theorem mayer_eq_ursell4 {α : Type} (V : List α) (close : α → α → Bool) :
    factIndep4 V close
      - (V.length : Int) ^ 4
      - 6 * (V.length : Int) ^ 2 * totalUrsell2 V close
      - 4 * (V.length : Int) * totalUrsell3 V close
      - 3 * (totalUrsell2 V close) ^ 2 =
      totalUrsell4 V close := by
  unfold factIndep4 totalUrsell4
  let N : Int := (V.length : Int)
  let S2 : Int := totalUrsell2 V close
  let S3 : Int := totalUrsell3 V close
  rw [sumMapInt_congr fun _ _ => sumMapInt_congr fun _ _ => sumMapInt_congr fun _ _ =>
        sumMapInt_congr fun _ _ => indep_expand4 _ _ _ _ _ _]
  simp only [sumMapInt_add]
  have hC1 : (sumMapInt V fun _ => sumMapInt V fun _ => sumMapInt V fun _ => sumMapInt V fun _ => (1 : Int)) = N ^ 4 := by
    simp only [sumMapInt_const]; change N * (N * (N * (N * 1))) = N ^ 4
    simp [Int.pow_succ, Int.pow_zero, Int.mul_assoc]
  have hN2 : N * (N * S2) = N ^ 2 * S2 := by
    simp [Int.pow_succ, Int.pow_zero, Int.mul_assoc]
  have hP01 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun _ => sumMapInt V fun _ => ursell2 (close v0 v1)) = N ^ 2 * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; exact hN2
  have hP02 : (sumMapInt V fun v0 => sumMapInt V fun _ => sumMapInt V fun v2 => sumMapInt V fun _ => ursell2 (close v0 v2)) = N ^ 2 * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; exact hN2
  have hP03 : (sumMapInt V fun v0 => sumMapInt V fun _ => sumMapInt V fun _ => sumMapInt V fun v3 => ursell2 (close v0 v3)) = N ^ 2 * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; exact hN2
  have hP12 : (sumMapInt V fun _ => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun _ => ursell2 (close v1 v2)) = N ^ 2 * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; exact hN2
  have hP13 : (sumMapInt V fun _ => sumMapInt V fun v1 => sumMapInt V fun _ => sumMapInt V fun v3 => ursell2 (close v1 v3)) = N ^ 2 * S2 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; exact hN2
  have hP23 : (sumMapInt V fun _ => sumMapInt V fun _ => sumMapInt V fun v2 => sumMapInt V fun v3 => ursell2 (close v2 v3)) = N ^ 2 * S2 := by
    simp only [sumMapInt_const]; exact hN2
  have hT012 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun _ =>
      ursell3 (close v0 v1) (close v0 v2) (close v1 v2)) = N * S3 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; rfl
  have hT013 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun _ => sumMapInt V fun v3 =>
      ursell3 (close v0 v1) (close v0 v3) (close v1 v3)) = N * S3 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; rfl
  have hT023 : (sumMapInt V fun v0 => sumMapInt V fun _ => sumMapInt V fun v2 => sumMapInt V fun v3 =>
      ursell3 (close v0 v2) (close v0 v3) (close v2 v3)) = N * S3 := by
    simp only [sumMapInt_const, sumMapInt_const_mul]; rfl
  have hT123 : (sumMapInt V fun _ => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun v3 =>
      ursell3 (close v1 v2) (close v1 v3) (close v2 v3)) = N * S3 := by
    simp only [sumMapInt_const]; rfl
  have hD0123 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun v3 =>
      ursell2 (close v0 v1) * ursell2 (close v2 v3)) = S2 ^ 2 := by
    simp only [sumMapInt_const_mul, sumMapInt_mul_const]; change S2 * S2 = S2 ^ 2
    simp [Int.pow_succ, Int.pow_zero]
  have hD0213 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun v3 =>
      ursell2 (close v0 v2) * ursell2 (close v1 v3)) = S2 ^ 2 := by
    simp only [sumMapInt_const_mul, sumMapInt_mul_const]; change S2 * S2 = S2 ^ 2
    simp [Int.pow_succ, Int.pow_zero]
  have hD0312 : (sumMapInt V fun v0 => sumMapInt V fun v1 => sumMapInt V fun v2 => sumMapInt V fun v3 =>
      ursell2 (close v0 v3) * ursell2 (close v1 v2)) = S2 ^ 2 := by
    simp only [sumMapInt_mul_const, sumMapInt_const_mul]; change S2 * S2 = S2 ^ 2
    simp [Int.pow_succ, Int.pow_zero]
  rw [hC1, hP01, hP02, hP03, hP12, hP13, hP23, hT012, hT013, hT023, hT123, hD0123, hD0213, hD0312]
  have h6 : N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 =
      6 * N ^ 2 * S2 := by
    have : 6 * N ^ 2 * S2 = (1 + 1 + 1 + 1 + 1 + 1) * (N ^ 2 * S2) := by rw [Int.mul_assoc]; rfl
    rw [this]; repeat rw [Int.add_mul]
    rw [Int.one_mul]
  have h4 : N * S3 + N * S3 + N * S3 + N * S3 = 4 * N * S3 := by
    have : 4 * N * S3 = (1 + 1 + 1 + 1) * (N * S3) := by rw [Int.mul_assoc]; rfl
    rw [this]; repeat rw [Int.add_mul]
    rw [Int.one_mul]
  have h3 : S2 ^ 2 + S2 ^ 2 + S2 ^ 2 = 3 * S2 ^ 2 := by
    have : 3 * S2 ^ 2 = (1 + 1 + 1) * S2 ^ 2 := rfl
    rw [this]; repeat rw [Int.add_mul]
    rw [Int.one_mul]
  change N ^ 4 + (N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2 + N ^ 2 * S2) +
    (N * S3 + N * S3 + N * S3 + N * S3) + (S2 ^ 2 + S2 ^ 2 + S2 ^ 2) + _ -
    N ^ 4 - 6 * N ^ 2 * S2 - 4 * N * S3 - 3 * S2 ^ 2 = _
  rw [h6, h4, h3]
  omega

/-! ## Section 5: Rooted Ursell Sums & Exact Wrapping-Girth Bijection (`n, m ≥ 5`, `k ≤ 4`) -/

def rootedUrsell2 (n : Nat) (hn : 0 < n) (d : Nat) : Int :=
  let v0 := vecZero n hn d
  sumMapInt (allVec n d) fun v1 => ursell2 (strongClose n v0 v1)

def rootedUrsell3 (n : Nat) (hn : 0 < n) (d : Nat) : Int :=
  let v0 := vecZero n hn d
  sumMapInt (allVec n d) fun v1 => sumMapInt (allVec n d) fun v2 =>
    ursell3 (strongClose n v0 v1) (strongClose n v0 v2) (strongClose n v1 v2)

def rootedUrsell4 (n : Nat) (hn : 0 < n) (d : Nat) : Int :=
  let v0 := vecZero n hn d
  sumMapInt (allVec n d) fun v1 => sumMapInt (allVec n d) fun v2 => sumMapInt (allVec n d) fun v3 =>
    ursell4 (strongClose n v0 v1) (strongClose n v0 v2) (strongClose n v0 v3)
            (strongClose n v1 v2) (strongClose n v1 v3) (strongClose n v2 v3)

theorem sumMapInt_allVec_shift (n : Nat) (hn : 0 < n) (d : Nat) (t : Vec (Fin n) d)
    (f : Vec (Fin n) d → Int) :
    sumMapInt (allVec n d) (fun v => f (vecSub n hn v t)) = sumMapInt (allVec n d) f := by
  refine sumMapInt_bij (allVec_nodup n d) (allVec_nodup n d)
    (fun v => vecSub n hn v t) (fun v => f (vecSub n hn v t)) f
    (fun _ _ => allVec_mem n _)
    (fun _ _ _ _ hab => by simpa [vecAdd_vecSub] using congrArg (fun x => vecAdd n hn x t) hab)
    (fun b _ => ⟨vecAdd n hn b t, allVec_mem n _, vecSub_vecAdd n hn b t⟩)
    (fun _ _ => rfl)

theorem totalUrsell2_eq_rooted (n : Nat) (hn : 0 < n) (d : Nat) :
    totalUrsell2 (allVec n d) (strongClose n) = (n ^ d : Int) * rootedUrsell2 n hn d := by
  unfold totalUrsell2 rootedUrsell2
  have hrow : ∀ v0 : Vec (Fin n) d,
      (sumMapInt (allVec n d) fun v1 => ursell2 (strongClose n v0 v1)) =
      (sumMapInt (allVec n d) fun v1 => ursell2 (strongClose n (vecZero n hn d) v1)) := by
    intro v0
    rw [← sumMapInt_allVec_shift n hn d v0 (fun v1 => ursell2 (strongClose n (vecZero n hn d) v1))]
    refine sumMapInt_congr fun v1 _ => ?_
    have h := strongClose_vecSub n hn v0 v0 v1
    rw [vecSub_self n hn v0] at h
    exact congrArg ursell2 h.symm
  rw [sumMapInt_congr (fun v0 _ => hrow v0), sumMapInt_const, allVec_length]; simp

theorem totalUrsell3_eq_rooted (n : Nat) (hn : 0 < n) (d : Nat) :
    totalUrsell3 (allVec n d) (strongClose n) = (n ^ d : Int) * rootedUrsell3 n hn d := by
  unfold totalUrsell3 rootedUrsell3
  have hrow : ∀ v0 : Vec (Fin n) d,
      (sumMapInt (allVec n d) fun v1 => sumMapInt (allVec n d) fun v2 =>
        ursell3 (strongClose n v0 v1) (strongClose n v0 v2) (strongClose n v1 v2)) =
      (sumMapInt (allVec n d) fun v1 => sumMapInt (allVec n d) fun v2 =>
        ursell3 (strongClose n (vecZero n hn d) v1) (strongClose n (vecZero n hn d) v2) (strongClose n v1 v2)) := by
    intro v0
    rw [← sumMapInt_allVec_shift n hn d v0 (fun v1 => sumMapInt (allVec n d) fun v2 =>
        ursell3 (strongClose n (vecZero n hn d) v1) (strongClose n (vecZero n hn d) v2) (strongClose n v1 v2))]
    refine sumMapInt_congr fun v1 _ => ?_
    rw [← sumMapInt_allVec_shift n hn d v0 (fun v2 =>
        ursell3 (strongClose n (vecZero n hn d) (vecSub n hn v1 v0)) (strongClose n (vecZero n hn d) v2)
          (strongClose n (vecSub n hn v1 v0) v2))]
    refine sumMapInt_congr fun v2 _ => ?_
    have h1 := strongClose_vecSub n hn v0 v0 v1
    have h2 := strongClose_vecSub n hn v0 v0 v2
    have h3 := strongClose_vecSub n hn v0 v1 v2
    rw [vecSub_self n hn v0] at h1 h2
    rw [h1, h2, h3]
  rw [sumMapInt_congr (fun v0 _ => hrow v0), sumMapInt_const, allVec_length]; simp

theorem totalUrsell4_eq_rooted (n : Nat) (hn : 0 < n) (d : Nat) :
    totalUrsell4 (allVec n d) (strongClose n) = (n ^ d : Int) * rootedUrsell4 n hn d := by
  unfold totalUrsell4 rootedUrsell4
  have hrow : ∀ v0 : Vec (Fin n) d,
      (sumMapInt (allVec n d) fun v1 => sumMapInt (allVec n d) fun v2 => sumMapInt (allVec n d) fun v3 =>
        ursell4 (strongClose n v0 v1) (strongClose n v0 v2) (strongClose n v0 v3)
                (strongClose n v1 v2) (strongClose n v1 v3) (strongClose n v2 v3)) =
      (sumMapInt (allVec n d) fun v1 => sumMapInt (allVec n d) fun v2 => sumMapInt (allVec n d) fun v3 =>
        ursell4 (strongClose n (vecZero n hn d) v1) (strongClose n (vecZero n hn d) v2)
                (strongClose n (vecZero n hn d) v3) (strongClose n v1 v2)
                (strongClose n v1 v3) (strongClose n v2 v3)) := by
    intro v0
    rw [← sumMapInt_allVec_shift n hn d v0 (fun v1 => sumMapInt (allVec n d) fun v2 =>
        sumMapInt (allVec n d) fun v3 =>
          ursell4 (strongClose n (vecZero n hn d) v1) (strongClose n (vecZero n hn d) v2)
                  (strongClose n (vecZero n hn d) v3) (strongClose n v1 v2)
                  (strongClose n v1 v3) (strongClose n v2 v3))]
    refine sumMapInt_congr fun v1 _ => ?_
    rw [← sumMapInt_allVec_shift n hn d v0 (fun v2 => sumMapInt (allVec n d) fun v3 =>
          ursell4 (strongClose n (vecZero n hn d) (vecSub n hn v1 v0))
                  (strongClose n (vecZero n hn d) v2)
                  (strongClose n (vecZero n hn d) v3)
                  (strongClose n (vecSub n hn v1 v0) v2)
                  (strongClose n (vecSub n hn v1 v0) v3)
                  (strongClose n v2 v3))]
    refine sumMapInt_congr fun v2 _ => ?_
    rw [← sumMapInt_allVec_shift n hn d v0 (fun v3 =>
          ursell4 (strongClose n (vecZero n hn d) (vecSub n hn v1 v0))
                  (strongClose n (vecZero n hn d) (vecSub n hn v2 v0))
                  (strongClose n (vecZero n hn d) v3)
                  (strongClose n (vecSub n hn v1 v0) (vecSub n hn v2 v0))
                  (strongClose n (vecSub n hn v1 v0) v3)
                  (strongClose n (vecSub n hn v2 v0) v3))]
    refine sumMapInt_congr fun v3 _ => ?_
    have h01 := strongClose_vecSub n hn v0 v0 v1
    have h02 := strongClose_vecSub n hn v0 v0 v2
    have h03 := strongClose_vecSub n hn v0 v0 v3
    have h12 := strongClose_vecSub n hn v0 v1 v2
    have h13 := strongClose_vecSub n hn v0 v1 v3
    have h23 := strongClose_vecSub n hn v0 v2 v3
    rw [vecSub_self n hn v0] at h01 h02 h03
    rw [h01, h02, h03, h12, h13, h23]
  rw [sumMapInt_congr (fun v0 _ => hrow v0), sumMapInt_const, allVec_length]; simp

/-! ### Exact 1D Signed-Integer No-Wrap Lifting for ALL `n ≥ 5` and `k ≤ 4` -/

def intClose (a b : Int) : Bool := decide (Int.natAbs (a - b) ≤ 1)

def strongCloseInt : {d : Nat} → Vec Int d → Vec Int d → Bool
  | 0, _, _ => true
  | _ + 1, (a, as), (b, bs) => intClose a b && strongCloseInt as bs

def vecIntZero : (d : Nat) → Vec Int d
  | 0 => PUnit.unit
  | d + 1 => (0, vecIntZero d)

def intBox (B : Nat) : List Int :=
  (List.range (2 * B + 1)).map (fun i : Nat => (i : Int) - (B : Int))

theorem intBox_mem (B : Nat) (x : Int) : x ∈ intBox B ↔ (-(B : Int) ≤ x ∧ x ≤ (B : Int)) := by
  unfold intBox
  constructor
  · intro hx
    rcases List.mem_map.mp hx with ⟨i, hi, rfl⟩
    have hlt : i < 2 * B + 1 := List.mem_range.mp hi
    omega
  · rintro ⟨hlo, hhi⟩
    exact List.mem_map.mpr ⟨(x + (B : Int)).toNat, List.mem_range.mpr (by omega), by omega⟩

private theorem range_nodup : (n : Nat) → (List.range n).Nodup
  | 0 => List.nodup_nil
  | n + 1 => by
    rw [List.range_succ]
    refine nodup_of_append (range_nodup n) (nodup_singleton' n) ?_
    intro a ha hb
    have hlt : a < n := List.mem_range.mp ha
    simp only [List.mem_singleton] at hb
    omega

theorem intBox_nodup (B : Nat) : (intBox B).Nodup :=
  nodup_map_of_inj (range_nodup (2 * B + 1)) (fun _ _ _ _ h => by omega)

def intToZMod (n : Nat) (hn : 0 < n) (x : Int) : Fin n :=
  ⟨((x % (n : Int) + (n : Int)) % (n : Int)).toNat, by
    have h0 : 0 ≤ (x % (n : Int) + (n : Int)) % (n : Int) := Int.emod_nonneg _ (by omega)
    have h1 : (x % (n : Int) + (n : Int)) % (n : Int) < (n : Int) := Int.emod_lt_of_pos _ (by omega)
    omega⟩

def vecIntToZMod (n : Nat) (hn : 0 < n) : {d : Nat} → Vec Int d → Vec (Fin n) d
  | 0, _ => PUnit.unit
  | _ + 1, (x, xs) => (intToZMod n hn x, vecIntToZMod n hn xs)

private theorem intToZMod_eq_emod (n : Nat) (hn : 0 < n) (x : Int) :
    ((intToZMod n hn x).val : Int) = x % (n : Int) := by
  unfold intToZMod; simp only
  have h1 : (x % (n : Int) + (n : Int)) % (n : Int) = x % (n : Int) := by
    rw [Int.add_emod_right, Int.emod_emod]
  have h0 : 0 ≤ x % (n : Int) := Int.emod_nonneg _ (by omega)
  rw [h1]; omega

theorem intToZMod_eq_iff (n : Nat) (hn : 5 ≤ n) (x y : Int) (hd : Int.natAbs (x - y) ≤ 4) :
    intToZMod n (by omega) x = intToZMod n (by omega) y ↔ x = y := by
  constructor
  · intro h
    have hv : ((intToZMod n (by omega) x).val : Int) = ((intToZMod n (by omega) y).val : Int) := by
      rw [congrArg Fin.val h]
    rw [intToZMod_eq_emod, intToZMod_eq_emod] at hv
    have hdvd : (n : Int) ∣ (x - y) := Int.dvd_of_emod_eq_zero (by
      rw [Int.sub_emod, hv, Int.sub_self, Int.zero_emod])
    rcases hdvd with ⟨q, hq⟩
    have hq0 : q = 0 := by
      by_cases hp : 1 ≤ q
      · have := Int.mul_le_mul_of_nonneg_left hp (show (0 : Int) ≤ n by omega); omega
      · by_cases hm : q ≤ -1
        · have := Int.mul_le_mul_of_nonneg_left hm (show (0 : Int) ≤ n by omega); omega
        · omega
    subst hq0; omega
  · rintro rfl; rfl

private theorem mod_neg_small (n k : Int) (hk : 1 ≤ k) (hkn : k < n) :
    (-k) % n = n - k := by
  have h : -k = (n - k) + n * (-1) := by omega
  rw [h, Int.add_mul_emod_self_left, Int.emod_eq_of_lt (by omega) (by omega)]

theorem intToZMod_close_iff (n : Nat) (hn : 5 ≤ n) (x y : Int) (hd : Int.natAbs (x - y) ≤ 3) :
    cycleClose n (intToZMod n (by omega) x) (intToZMod n (by omega) y) = intClose x y := by
  have hsub : ∀ a b : Int,
      ((intToZMod n (by omega) a).val + n - (intToZMod n (by omega) b).val) % n =
        ((a - b) % (n : Int)).toNat := by
    intro a b
    have ha := intToZMod_eq_emod n (by omega) a
    have hb := intToZMod_eq_emod n (by omega) b
    have hblt : (intToZMod n (by omega) b).val < n := (intToZMod n (by omega) b).isLt
    have hI : ((((intToZMod n (by omega) a).val + n - (intToZMod n (by omega) b).val) % n : Nat) : Int) =
        (a - b) % (n : Int) := by
      rw [Int.natCast_emod, Int.natCast_sub (by omega), Int.natCast_add, ha, hb]
      rw [Int.sub_emod, Int.add_emod_right, Int.emod_emod, Int.emod_emod, ← Int.sub_emod]
    have h0 : 0 ≤ (a - b) % (n : Int) := Int.emod_nonneg _ (by omega)
    omega
  unfold cycleClose leeDist intClose
  rw [hsub x y, hsub y x]
  have hcase : x - y = -3 ∨ x - y = -2 ∨ x - y = -1 ∨ x - y = 0 ∨
               x - y = 1 ∨ x - y = 2 ∨ x - y = 3 := by omega
  rcases hcase with h | h | h | h | h | h | h
  · have hyx : y - x = 3 := by omega
    rw [h, hyx, mod_neg_small n 3 (by omega) (by omega), Int.emod_eq_of_lt (by omega) (by omega)]
    apply Bool.eq_iff_iff.mpr; simp; omega
  · have hyx : y - x = 2 := by omega
    rw [h, hyx, mod_neg_small n 2 (by omega) (by omega), Int.emod_eq_of_lt (by omega) (by omega)]
    apply Bool.eq_iff_iff.mpr; simp; omega
  · have hyx : y - x = 1 := by omega
    rw [h, hyx, mod_neg_small n 1 (by omega) (by omega), Int.emod_eq_of_lt (by omega) (by omega)]
    apply Bool.eq_iff_iff.mpr; simp; omega
  · have hyx : y - x = 0 := by omega
    rw [h, hyx]; simp
  · have hyx : y - x = -1 := by omega
    rw [h, hyx, Int.emod_eq_of_lt (by omega) (by omega), mod_neg_small n 1 (by omega) (by omega)]
    apply Bool.eq_iff_iff.mpr; simp; omega
  · have hyx : y - x = -2 := by omega
    rw [h, hyx, Int.emod_eq_of_lt (by omega) (by omega), mod_neg_small n 2 (by omega) (by omega)]
    apply Bool.eq_iff_iff.mpr; simp; omega
  · have hyx : y - x = -3 := by omega
    rw [h, hyx, Int.emod_eq_of_lt (by omega) (by omega), mod_neg_small n 3 (by omega) (by omega)]
    apply Bool.eq_iff_iff.mpr; simp; omega

def rotGap (n : Nat) (gap x : Fin n) : Nat :=
  (x.val + n - (gap.val + 1)) % n

theorem rotGap_lt_sub_one (n : Nat) (gap x : Fin n) (hne : x ≠ gap) :
    rotGap n gap x + 1 < n := by
  unfold rotGap
  have hlt : (x.val + n - (gap.val + 1)) % n < n := Nat.mod_lt _ (by have := x.isLt; omega)
  have hne_end : (x.val + n - (gap.val + 1)) % n ≠ n - 1 := by
    intro heq
    have hx := x.isLt; have hg := gap.isLt
    by_cases hcmp : gap.val + 1 ≤ x.val
    · have hsub : x.val + n - (gap.val + 1) = n + (x.val - (gap.val + 1)) := by omega
      rw [hsub, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)] at heq
      exact hne (Fin.ext (by omega))
    · rw [Nat.mod_eq_of_lt (by omega)] at heq
      exact hne (Fin.ext (by omega))
  omega

theorem intToZMod_rotGap_diff (n : Nat) (hn : 5 ≤ n) (gap a b : Fin n) :
    intToZMod n (by omega) ((rotGap n gap a : Int) - (rotGap n gap b : Int)) =
      zSub n (by omega) a b := by
  apply Fin.ext
  have hval := intToZMod_eq_emod n (by omega) ((rotGap n gap a : Int) - (rotGap n gap b : Int))
  change ((intToZMod n (by omega) ((rotGap n gap a : Int) - (rotGap n gap b : Int))).val) =
    (a.val + n - b.val) % n
  unfold rotGap at hval
  have ha := a.isLt; have hb := b.isLt; have hg := gap.isLt
  have hma : (((a.val + n - (gap.val + 1)) % n : Nat) : Int) % (n : Int) =
      ((a.val + n - (gap.val + 1) : Nat) : Int) % (n : Int) := by
    rw [Int.natCast_emod, Int.emod_emod]
  have hmb : (((b.val + n - (gap.val + 1)) % n : Nat) : Int) % (n : Int) =
      ((b.val + n - (gap.val + 1) : Nat) : Int) % (n : Int) := by
    rw [Int.natCast_emod, Int.emod_emod]
  rw [Int.sub_emod, hma, hmb, ← Int.sub_emod] at hval
  have hdiff : ((a.val + n - (gap.val + 1) : Nat) : Int) - ((b.val + n - (gap.val + 1) : Nat) : Int) =
      ((a.val + n - b.val : Nat) : Int) - (n : Int) := by omega
  rw [hdiff] at hval
  have hsub : (((a.val + n - b.val : Nat) : Int) - (n : Int)) % (n : Int) =
      ((a.val + n - b.val : Nat) : Int) % (n : Int) := by
    have : ((a.val + n - b.val : Nat) : Int) - (n : Int) =
        ((a.val + n - b.val : Nat) : Int) + (n : Int) * (-1) := by omega
    rw [this, Int.add_mul_emod_self_left]
  rw [hsub, ← Int.natCast_emod] at hval
  have heq_n := Int.ofNat.inj hval
  exact heq_n

theorem cycleClose_rotGap_iff (n : Nat) (hn : 5 ≤ n) (gap a b : Fin n)
    (ha : a ≠ gap) (hb : b ≠ gap) :
    cycleClose n a b = intClose (rotGap n gap a : Int) (rotGap n gap b : Int) := by
  have hra : rotGap n gap a < n - 1 := by have := rotGap_lt_sub_one n gap a ha; omega
  have hrb : rotGap n gap b < n - 1 := by have := rotGap_lt_sub_one n gap b hb; omega
  have hz : ∀ x : Fin n,
      zSub n (by omega) x (zAdd n (by omega) gap ⟨1, by omega⟩) =
        ⟨rotGap n gap x, Nat.mod_lt _ (by omega)⟩ := by
    intro x; apply Fin.ext
    unfold zSub zAdd rotGap; simp only
    have hx := x.isLt; have hg := gap.isLt
    by_cases hgl : gap.val + 1 < n
    · simp [Nat.mod_eq_of_lt hgl]
    · have hge : gap.val + 1 = n := by omega
      rw [hge, Nat.mod_self, Nat.sub_zero, Nat.add_mod_right, Nat.add_sub_cancel]
  have hrc := cycleClose_zSub n (by omega) (zAdd n (by omega) gap ⟨1, by omega⟩) a b
  rw [hz a, hz b] at hrc
  rw [← hrc]
  unfold cycleClose leeDist intClose; simp only
  have h1 : (rotGap n gap a + n - rotGap n gap b) % n =
      if rotGap n gap b ≤ rotGap n gap a then rotGap n gap a - rotGap n gap b
      else rotGap n gap a + n - rotGap n gap b := by
    split
    · next h =>
      have : rotGap n gap a + n - rotGap n gap b = n + (rotGap n gap a - rotGap n gap b) := by omega
      rw [this, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
    · next h => exact Nat.mod_eq_of_lt (by omega)
  have h2 : (rotGap n gap b + n - rotGap n gap a) % n =
      if rotGap n gap a ≤ rotGap n gap b then rotGap n gap b - rotGap n gap a
      else rotGap n gap b + n - rotGap n gap a := by
    split
    · next h =>
      have : rotGap n gap b + n - rotGap n gap a = n + (rotGap n gap b - rotGap n gap a) := by omega
      rw [this, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
    · next h => exact Nat.mod_eq_of_lt (by omega)
  rw [h1, h2]
  split <;> split <;> (apply Bool.eq_iff_iff.mpr; simp; omega)

/-- Constructive pigeonhole on `Fin n` (`n ≥ 5`): any 4 elements miss at least one element. -/
theorem exists_gap_fin4 (n : Nat) (hn : 5 ≤ n) (a0 a1 a2 a3 : Fin n) :
    ∃ g : Fin n, a0 ≠ g ∧ a1 ≠ g ∧ a2 ≠ g ∧ a3 ≠ g := by
  let used : List (Fin n) := [a0, a1, a2, a3]
  have hfind : ∀ xs : List (Fin n), xs.Nodup → used.length < xs.length → ∃ g ∈ xs, g ∉ used := by
    intro xs hnd hlt
    induction xs with
    | nil => simp at hlt
    | cons x rest ih =>
      by_cases hx : x ∈ used
      · have ⟨hxn, hrnd⟩ := List.nodup_cons.mp hnd
        have hlen_er : ∀ (ys : List (Fin n)), x ∈ ys → (ys.erase x).length + 1 = ys.length := by
          intro ys hxy
          have := List.length_erase_of_mem hxy
          have := List.length_pos_of_mem hxy
          omega
        -- Filter `rest` directly against `used`:
        by_cases hrem : ∃ g ∈ rest, g ∉ used
        · rcases hrem with ⟨g, hg, hgn⟩
          exact ⟨g, List.mem_cons_of_mem _ hg, hgn⟩
        · -- Every element of `x :: rest` is in `used`, contradicting `used.length < (x :: rest).length`!
          have hall_in : ∀ y ∈ (x :: rest), y ∈ used := by
            intro y hy
            cases hy with
            | head => exact hx
            | tail _ hmr =>
              exact Classical.byContradiction fun hn' => hrem ⟨y, hmr, hn'⟩
          have hle : ∀ (zs ys : List (Fin n)), zs.Nodup → (∀ y ∈ zs, y ∈ ys) → zs.length ≤ ys.length := by
            intro zs; induction zs with
            | nil => intro _ _ _; exact Nat.zero_le _
            | cons z zrest ihz =>
              intro ys hndz hinc
              have ⟨hzn, hzrnd⟩ := List.nodup_cons.mp hndz
              have hz := hinc z (List.mem_cons_self ..)
              have hpos := List.length_pos_of_mem hz
              have her := List.length_erase_of_mem hz
              have hih := ihz (ys.erase z) hzrnd fun w hw =>
                (List.mem_erase_of_ne (fun heq => hzn (by cases heq; exact hw))).mpr
                  (hinc w (List.mem_cons_of_mem _ hw))
              simp only [List.length_cons]; omega
          have := hle (x :: rest) used hnd hall_in
          omega
      · exact ⟨x, List.mem_cons_self .., hx⟩
  rcases hfind (allFin n) (allFin_nodup n) (by rw [allFin_length]; simp [used]; omega) with ⟨g, _, hgn⟩
  refine ⟨g, ?_, ?_, ?_, ?_⟩ <;> (intro h; subst h; exact hgn (by simp [used]))

/-- Connected 4-point subset of `Nat` under `|x - y| ≤ 1` has diameter `≤ 3`. -/
theorem connected_diam_le_3 (r0 r1 r2 r3 : Nat)
    (hc : conn4 (decide (Int.natAbs ((r0 : Int) - r1) ≤ 1))
                (decide (Int.natAbs ((r0 : Int) - r2) ≤ 1))
                (decide (Int.natAbs ((r0 : Int) - r3) ≤ 1))
                (decide (Int.natAbs ((r1 : Int) - r2) ≤ 1))
                (decide (Int.natAbs ((r1 : Int) - r3) ≤ 1))
                (decide (Int.natAbs ((r2 : Int) - r3) ≤ 1)) = true) :
    Int.natAbs ((r0 : Int) - r1) ≤ 3 ∧ Int.natAbs ((r0 : Int) - r2) ≤ 3 ∧
    Int.natAbs ((r0 : Int) - r3) ≤ 3 ∧ Int.natAbs ((r1 : Int) - r2) ≤ 3 ∧
    Int.natAbs ((r1 : Int) - r3) ≤ 3 ∧ Int.natAbs ((r2 : Int) - r3) ≤ 3 := by
  have hstep3 : ∀ {e01 e02 e03 e12 e13 e23 : Bool} {P1 P2 P3 : Prop},
      conn4 e01 e02 e03 e12 e13 e23 = true →
      (e01 = true → P1) → (e02 = true → P2) → (e03 = true → P3) →
      (e12 = true → P1 → P2) → (e12 = true → P2 → P1) →
      (e13 = true → P1 → P3) → (e13 = true → P3 → P1) →
      (e23 = true → P2 → P3) → (e23 = true → P3 → P2) →
      P1 ∧ P2 ∧ P3 := by
    intro e01 e02 e03 e12 e13 e23 P1 P2 P3 hc' s01 s02 s03 s12 s21 s13 s31 s23 s32
    have st : ∀ {x1 x2 x3 : Bool},
        (x1 = true → P1) → (x2 = true → P2) → (x3 = true → P3) →
        ((x1 || (x2 && e12) || (x3 && e13)) = true → P1) ∧
        ((x2 || (x1 && e12) || (x3 && e23)) = true → P2) ∧
        ((x3 || (x1 && e13) || (x2 && e23)) = true → P3) := by
      intro x1 x2 x3 h1 h2 h3
      refine ⟨?_, ?_, ?_⟩
      · intro h; simp only [Bool.or_eq_true, Bool.and_eq_true] at h
        rcases h with (h | ⟨h, he⟩) | ⟨h, he⟩; exact h1 h; exact s21 he (h2 h); exact s31 he (h3 h)
      · intro h; simp only [Bool.or_eq_true, Bool.and_eq_true] at h
        rcases h with (h | ⟨h, he⟩) | ⟨h, he⟩; exact h2 h; exact s12 he (h1 h); exact s32 he (h3 h)
      · intro h; simp only [Bool.or_eq_true, Bool.and_eq_true] at h
        rcases h with (h | ⟨h, he⟩) | ⟨h, he⟩; exact h3 h; exact s13 he (h1 h); exact s23 he (h2 h)
    have ⟨r1, r2, r3⟩ := st s01 s02 s03
    have ⟨q1, q2, q3⟩ := st r1 r2 r3
    have ⟨t1, t2, t3⟩ := st q1 q2 q3
    rw [conn4_iff_bfs] at hc'; simp only [Bool.and_eq_true] at hc'
    exact ⟨t1 hc'.1.1, t2 hc'.1.2, t3 hc'.2⟩
  have hno_gap : ∀ m : Nat, m ≠ r0 → m ≠ r1 → m ≠ r2 → m ≠ r3 →
      (r0 < m → r1 < m ∧ r2 < m ∧ r3 < m) ∧ (m < r0 → m < r1 ∧ m < r2 ∧ m < r3) := by
    intro m hm0 hm1 hm2 hm3
    constructor
    · intro h0
      exact hstep3 hc
        (fun h => by simp only [decide_eq_true_eq] at h; omega)
        (fun h => by simp only [decide_eq_true_eq] at h; omega)
        (fun h => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hb => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hc' => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hb => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hd' => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hc' => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hd' => by simp only [decide_eq_true_eq] at h; omega)
    · intro h0
      exact hstep3 hc
        (fun h => by simp only [decide_eq_true_eq] at h; omega)
        (fun h => by simp only [decide_eq_true_eq] at h; omega)
        (fun h => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hb => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hc' => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hb => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hd' => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hc' => by simp only [decide_eq_true_eq] at h; omega)
        (fun h hd' => by simp only [decide_eq_true_eq] at h; omega)
  have hpair : ∀ x y : Nat,
      (x = r0 ∨ x = r1 ∨ x = r2 ∨ x = r3) →
      (y = r0 ∨ y = r1 ∨ y = r2 ∨ y = r3) →
      Int.natAbs ((x : Int) - y) ≤ 3 := by
    intro x y hx hy
    have hgap : ∀ u v : Nat, u + 4 ≤ v →
        (u = r0 ∨ u = r1 ∨ u = r2 ∨ u = r3) →
        (v = r0 ∨ v = r1 ∨ v = r2 ∨ v = r3) →
        ∃ m : Nat, u < m ∧ m < v ∧ m ≠ r0 ∧ m ≠ r1 ∧ m ≠ r2 ∧ m ≠ r3 := by
      intro u v huv hu hv
      by_cases g1 : u + 1 ≠ r0 ∧ u + 1 ≠ r1 ∧ u + 1 ≠ r2 ∧ u + 1 ≠ r3
      · exact ⟨u + 1, by omega, by omega, g1⟩
      · by_cases g2 : u + 2 ≠ r0 ∧ u + 2 ≠ r1 ∧ u + 2 ≠ r2 ∧ u + 2 ≠ r3
        · exact ⟨u + 2, by omega, by omega, g2⟩
        · by_cases g3 : u + 3 ≠ r0 ∧ u + 3 ≠ r1 ∧ u + 3 ≠ r2 ∧ u + 3 ≠ r3
          · exact ⟨u + 3, by omega, by omega, g3⟩
          · -- All 5 distinct numbers {u, u+1, u+2, u+3, v} cannot fit in {r0, r1, r2, r3}!
            exfalso
            have hm1 : u + 1 ∈ [r0, r1, r2, r3] := Classical.byContradiction fun h =>
              g1 ⟨fun e => h (by simp [e]), fun e => h (by simp [e]),
                  fun e => h (by simp [e]), fun e => h (by simp [e])⟩
            have hm2 : u + 2 ∈ [r0, r1, r2, r3] := Classical.byContradiction fun h =>
              g2 ⟨fun e => h (by simp [e]), fun e => h (by simp [e]),
                  fun e => h (by simp [e]), fun e => h (by simp [e])⟩
            have hm3 : u + 3 ∈ [r0, r1, r2, r3] := Classical.byContradiction fun h =>
              g3 ⟨fun e => h (by simp [e]), fun e => h (by simp [e]),
                  fun e => h (by simp [e]), fun e => h (by simp [e])⟩
            have hmu : u ∈ [r0, r1, r2, r3] := by rcases hu with rfl | rfl | rfl | rfl <;> simp
            have hmv : v ∈ [r0, r1, r2, r3] := by rcases hv with rfl | rfl | rfl | rfl <;> simp
            have h5nd : ([u, u + 1, u + 2, u + 3, v] : List Nat).Nodup := by
              simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false]
              refine ⟨by omega, by omega, by omega, by omega, not_false, List.nodup_nil⟩
            have hle : ∀ (zs ys : List Nat), zs.Nodup → (∀ w ∈ zs, w ∈ ys) → zs.length ≤ ys.length := by
              intro zs; induction zs with
              | nil => intro _ _ _; exact Nat.zero_le _
              | cons z zr ihz =>
                intro ys hndz hinc
                have ⟨hzn, hzr⟩ := List.nodup_cons.mp hndz
                have hz := hinc z (List.mem_cons_self ..)
                have hpos := List.length_pos_of_mem hz
                have her := List.length_erase_of_mem hz
                have hih := ihz (ys.erase z) hzr fun w hw =>
                  (List.mem_erase_of_ne (fun heq => hzn (by cases heq; exact hw))).mpr
                    (hinc w (List.mem_cons_of_mem _ hw))
                simp only [List.length_cons]; omega
            have hinc : ∀ w ∈ ([u, u + 1, u + 2, u + 3, v] : List Nat), w ∈ [r0, r1, r2, r3] := by
              intro w hw
              simp only [List.mem_cons, List.not_mem_nil, or_false] at hw
              rcases hw with rfl | rfl | rfl | rfl | rfl <;> assumption
            have h5le4 := hle _ _ h5nd hinc
            simp at h5le4
    by_cases hfar : x + 4 ≤ y
    · rcases hgap x y hfar hx hy with ⟨m, hxm, hmy, ha', hb', hc', hd'⟩
      by_cases ham : r0 < m
      · have ⟨_, _, _⟩ := (hno_gap m ha' hb' hc' hd').1 ham; omega
      · have ⟨_, _, _⟩ := (hno_gap m ha' hb' hc' hd').2 (by omega); omega
    · by_cases hfar2 : y + 4 ≤ x
      · rcases hgap y x hfar2 hy hx with ⟨m, hym, hmx, ha', hb', hc', hd'⟩
        by_cases ham : r0 < m
        · have ⟨_, _, _⟩ := (hno_gap m ha' hb' hc' hd').1 ham; omega
        · have ⟨_, _, _⟩ := (hno_gap m ha' hb' hc' hd').2 (by omega); omega
      · omega
  exact ⟨hpair r0 r1 (Or.inl rfl) (Or.inr (Or.inl rfl)),
         hpair r0 r2 (Or.inl rfl) (Or.inr (Or.inr (Or.inl rfl))),
         hpair r0 r3 (Or.inl rfl) (Or.inr (Or.inr (Or.inr rfl))),
         hpair r1 r2 (Or.inr (Or.inl rfl)) (Or.inr (Or.inr (Or.inl rfl))),
         hpair r1 r3 (Or.inr (Or.inl rfl)) (Or.inr (Or.inr (Or.inr rfl))),
         hpair r2 r3 (Or.inr (Or.inr (Or.inl rfl))) (Or.inr (Or.inr (Or.inr rfl)))⟩

/-- `rootedUrsell2` is IDENTICAL for all `n ≥ 5` and all `d : Nat` (equals `-3^d`). -/
theorem rootedUrsell2_eq_neg_three_pow (n : Nat) (hn : 5 ≤ n) (d : Nat) :
    rootedUrsell2 n (by omega) d = -(3 ^ d : Int) := by
  unfold rootedUrsell2
  have hc0 : countFin n (fun y => cycleClose n ⟨0, by omega⟩ y) = 3 := by
    unfold countFin
    have heq : countFilter (allFin n) (fun y => cycleClose n ⟨0, by omega⟩ y) =
        countFilter (allFin n) (fun y => decide (y.val = 0 ∨ y.val = 1 ∨ y.val = n - 1)) := by
      refine countFilter_congr fun y _ => ?_
      unfold cycleClose leeDist; simp only
      have hy := y.isLt
      have h1 : (0 + n - y.val) % n = if y.val = 0 then 0 else n - y.val := by
        by_cases h0 : y.val = 0
        · simp [h0]
        · simp [h0, Nat.mod_eq_of_lt (by omega : n - y.val < n)]
      have h2 : (y.val + n - 0) % n = y.val := by simp [Nat.add_mod_right, Nat.mod_eq_of_lt hy]
      rw [h1, h2]; split <;> (apply Bool.eq_iff_iff.mpr; simp; omega)
    rw [heq]
    have h3nd : ([⟨0, by omega⟩, ⟨1, by omega⟩, ⟨n - 1, by omega⟩] : List (Fin n)).Nodup := by
      simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false]
      refine ⟨?_, ?_, not_false, List.nodup_nil⟩
      · rintro (h | h)
        · have := congrArg Fin.val h; simp at this
        · have := congrArg Fin.val h; simp at this; omega
      · intro h; have := congrArg Fin.val h; simp at this; omega
    have hp : ((allFin n).filter fun y => decide (y.val = 0 ∨ y.val = 1 ∨ y.val = n - 1)).Perm
        [⟨0, by omega⟩, ⟨1, by omega⟩, ⟨n - 1, by omega⟩] := by
      refine perm_of_nodup_equiv ((allFin_nodup n).filter _) h3nd ?_
      intro a
      simp only [List.mem_filter, decide_eq_true_eq, List.mem_cons, List.not_mem_nil, or_false]
      constructor
      · rintro ⟨_, h | h | h⟩
        · exact Or.inl (Fin.ext h)
        · exact Or.inr (Or.inl (Fin.ext h))
        · exact Or.inr (Or.inr (Fin.ext h))
      · rintro (rfl | rfl | rfl) <;> exact ⟨allFin_mem _, by simp⟩
    exact hp.length_eq
  have hsum : ∀ l : List (Vec (Fin n) d),
      sumMapInt l (fun v1 => ursell2 (strongClose n (vecZero n (by omega) d) v1)) =
      -(countFilter l (fun v1 => strongClose n (vecZero n (by omega) d) v1) : Int) := by
    intro l; induction l with
    | nil => simp [sumMapInt, countFilter]
    | cons a _ ih =>
      rw [sumMapInt, countFilter_cons, ih]; unfold ursell2
      cases strongClose n (vecZero n (by omega) d) a <;> simp <;> omega
  rw [hsum]
  have hcnt : ∀ k : Nat, countFilter (allVec n k) (fun v1 => strongClose n (vecZero n (by omega) k) v1) = 3 ^ k := by
    intro k; induction k with
    | zero => simp [allVec, strongClose, countFilter]
    | succ k ih =>
      unfold allVec vecZero
      rw [countFilter_flatMap]
      have hinner : ∀ x : Fin n,
          countFilter ((allVec n k).map fun xs => (x, xs))
            (fun v : Vec (Fin n) (k + 1) => strongClose n (d := k + 1) (⟨0, by omega⟩, vecZero n (by omega) k) v) =
          (if cycleClose n ⟨0, by omega⟩ x then 1 else 0) *
            countFilter (allVec n k) (fun xs => strongClose n (vecZero n (by omega) k) xs) := by
        intro x; rw [countFilter_map]
        have hstep : (fun xs : Vec (Fin n) k =>
            strongClose n (d := k + 1) (⟨0, by omega⟩, vecZero n (by omega) k) (x, xs)) =
          (fun xs => cycleClose n ⟨0, by omega⟩ x && strongClose n (vecZero n (by omega) k) xs) := rfl
        rw [hstep]
        cases hx : cycleClose n ⟨0, by omega⟩ x
        · simp [countFilter]
        · simp
      simp only [hinner]
      rw [sumMap_mul_const, sumMap_ite_eq_countFilter]
      change countFin n (fun x => cycleClose n ⟨0, by omega⟩ x) * _ = _
      rw [hc0, ih, Nat.pow_succ, Nat.mul_comm]
  rw [hcnt d]; simp

def isConnInt3 (a0 a1 a2 : Int) : Bool := conn3 (intClose a0 a1) (intClose a0 a2) (intClose a1 a2)
def validLift3 (a1 a2 : Int) : Bool :=
  isConnInt3 0 a1 a2 && decide (Int.natAbs a1 ≤ 2 ∧ Int.natAbs a2 ≤ 2 ∧ Int.natAbs (a1 - a2) ≤ 2)

def isConnInt4 (a0 a1 a2 a3 : Int) : Bool :=
  conn4 (intClose a0 a1) (intClose a0 a2) (intClose a0 a3)
        (intClose a1 a2) (intClose a1 a3) (intClose a2 a3)
def validLift4 (a1 a2 a3 : Int) : Bool :=
  isConnInt4 0 a1 a2 a3 &&
  decide (Int.natAbs a1 ≤ 3 ∧ Int.natAbs a2 ≤ 3 ∧ Int.natAbs a3 ≤ 3 ∧
          Int.natAbs (a1 - a2) ≤ 3 ∧ Int.natAbs (a1 - a3) ≤ 3 ∧ Int.natAbs (a2 - a3) ≤ 3)

def connFin3 (n : Nat) (hn : 0 < n) (v1 v2 : Fin n) : Bool :=
  conn3 (cycleClose n ⟨0, hn⟩ v1) (cycleClose n ⟨0, hn⟩ v2) (cycleClose n v1 v2)
def connFin4 (n : Nat) (hn : 0 < n) (v1 v2 v3 : Fin n) : Bool :=
  conn4 (cycleClose n ⟨0, hn⟩ v1) (cycleClose n ⟨0, hn⟩ v2) (cycleClose n ⟨0, hn⟩ v3)
        (cycleClose n v1 v2) (cycleClose n v1 v3) (cycleClose n v2 v3)

private theorem conn3_and_mono (a b c a' b' c' : Bool)
    (h : conn3 (a && a') (b && b') (c && c') = true) :
    conn3 a b c = true ∧ conn3 a' b' c' = true := by
  revert a b c a' b' c' h; decide

private theorem bool_imp_or {a b c d : Bool} (h1 : a = true → c = true) (h2 : b = true → d = true) :
    (a || b) = true → (c || d) = true := by
  cases a <;> cases b <;> cases c <;> cases d <;> simp_all

private theorem bool_imp_and {a b c d : Bool} (h1 : a = true → c = true) (h2 : b = true → d = true) :
    (a && b) = true → (c && d) = true := by
  cases a <;> cases b <;> cases c <;> cases d <;> simp_all

private theorem conn4_mono {a b c d e f a' b' c' d' e' f' : Bool}
    (ha : a = true → a' = true) (hb : b = true → b' = true) (hc : c = true → c' = true)
    (hd : d = true → d' = true) (he : e = true → e' = true) (hf : f = true → f' = true)
    (h : conn4 a b c d e f = true) : conn4 a' b' c' d' e' f' = true := by
  unfold conn4 at h ⊢
  simp only [Bool.and_eq_true, Bool.or_eq_true] at h ⊢
  refine ⟨⟨⟨⟨⟨⟨?_, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩, ?_⟩
  · rcases h.1.1.1.1.1.1 with (x | x) | x; exact Or.inl (Or.inl (ha x)); exact Or.inl (Or.inr (hb x)); exact Or.inr (hc x)
  · rcases h.1.1.1.1.1.2 with (x | x) | x; exact Or.inl (Or.inl (ha x)); exact Or.inl (Or.inr (hd x)); exact Or.inr (he x)
  · rcases h.1.1.1.1.2 with (x | x) | x; exact Or.inl (Or.inl (hb x)); exact Or.inl (Or.inr (hd x)); exact Or.inr (hf x)
  · rcases h.1.1.1.2 with (x | x) | x; exact Or.inl (Or.inl (hc x)); exact Or.inl (Or.inr (he x)); exact Or.inr (hf x)
  · rcases h.1.1.2 with ((x | x) | x) | x
    exact Or.inl (Or.inl (Or.inl (hb x))); exact Or.inl (Or.inl (Or.inr (hc x)))
    exact Or.inl (Or.inr (hd x)); exact Or.inr (he x)
  · rcases h.1.2 with ((x | x) | x) | x
    exact Or.inl (Or.inl (Or.inl (ha x))); exact Or.inl (Or.inl (Or.inr (hc x)))
    exact Or.inl (Or.inr (hd x)); exact Or.inr (hf x)
  · rcases h.2 with ((x | x) | x) | x
    exact Or.inl (Or.inl (Or.inl (ha x))); exact Or.inl (Or.inl (Or.inr (hb x)))
    exact Or.inl (Or.inr (he x)); exact Or.inr (hf x)

private theorem conn4_and_mono (a b c d e f a' b' c' d' e' f' : Bool)
    (h : conn4 (a && a') (b && b') (c && c') (d && d') (e && e') (f && f') = true) :
    conn4 a b c d e f = true ∧ conn4 a' b' c' d' e' f' = true :=
  ⟨conn4_mono (fun x => (Bool.and_eq_true _ _ |>.mp x).1) (fun x => (Bool.and_eq_true _ _ |>.mp x).1)
              (fun x => (Bool.and_eq_true _ _ |>.mp x).1) (fun x => (Bool.and_eq_true _ _ |>.mp x).1)
              (fun x => (Bool.and_eq_true _ _ |>.mp x).1) (fun x => (Bool.and_eq_true _ _ |>.mp x).1) h,
   conn4_mono (fun x => (Bool.and_eq_true _ _ |>.mp x).2) (fun x => (Bool.and_eq_true _ _ |>.mp x).2)
              (fun x => (Bool.and_eq_true _ _ |>.mp x).2) (fun x => (Bool.and_eq_true _ _ |>.mp x).2)
              (fun x => (Bool.and_eq_true _ _ |>.mp x).2) (fun x => (Bool.and_eq_true _ _ |>.mp x).2) h⟩

/-- Linear-time 3-round BFS propagation lemma for any `Prop` predicates `(P1, P2, P3)`. -/
private theorem conn4_propagate {e01 e02 e03 e12 e13 e23 : Bool} {P1 P2 P3 : Prop}
    (hc : conn4 e01 e02 e03 e12 e13 e23 = true)
    (s01 : e01 = true → P1) (s02 : e02 = true → P2) (s03 : e03 = true → P3)
    (s12 : e12 = true → P1 → P2) (s21 : e12 = true → P2 → P1)
    (s13 : e13 = true → P1 → P3) (s31 : e13 = true → P3 → P1)
    (s23 : e23 = true → P2 → P3) (s32 : e23 = true → P3 → P2) :
    P1 ∧ P2 ∧ P3 := by
  have step : ∀ {x1 x2 x3 : Bool},
      (x1 = true → P1) → (x2 = true → P2) → (x3 = true → P3) →
      ((x1 || (x2 && e12) || (x3 && e13)) = true → P1) ∧
      ((x2 || (x1 && e12) || (x3 && e23)) = true → P2) ∧
      ((x3 || (x1 && e13) || (x2 && e23)) = true → P3) := by
    intro x1 x2 x3 h1 h2 h3
    refine ⟨?_, ?_, ?_⟩
    · intro h; simp only [Bool.or_eq_true, Bool.and_eq_true] at h
      rcases h with (h | ⟨h, he⟩) | ⟨h, he⟩
      · exact h1 h
      · exact s21 he (h2 h)
      · exact s31 he (h3 h)
    · intro h; simp only [Bool.or_eq_true, Bool.and_eq_true] at h
      rcases h with (h | ⟨h, he⟩) | ⟨h, he⟩
      · exact h2 h
      · exact s12 he (h1 h)
      · exact s32 he (h3 h)
    · intro h; simp only [Bool.or_eq_true, Bool.and_eq_true] at h
      rcases h with (h | ⟨h, he⟩) | ⟨h, he⟩
      · exact h3 h
      · exact s13 he (h1 h)
      · exact s23 he (h2 h)
  have ⟨r1, r2, r3⟩ := step s01 s02 s03
  have ⟨q1, q2, q3⟩ := step r1 r2 r3
  have ⟨t1, t2, t3⟩ := step q1 q2 q3
  rw [conn4_iff_bfs] at hc
  simp only [Bool.and_eq_true] at hc
  exact ⟨t1 hc.1.1, t2 hc.1.2, t3 hc.2⟩

theorem lift3_exists_1d (n : Nat) (hn : 5 ≤ n) (v1 v2 : Fin n)
    (hc : connFin3 n (by omega) v1 v2 = true) :
    ∃ a1 a2 : Int, validLift3 a1 a2 = true ∧
      intToZMod n (by omega) a1 = v1 ∧ intToZMod n (by omega) a2 = v2 := by
  rcases exists_gap_fin4 n hn ⟨0, by omega⟩ v1 v2 v2 with ⟨gap, hg0, hg1, hg2, _⟩
  let r0 := rotGap n gap ⟨0, by omega⟩
  let r1 := rotGap n gap v1
  let r2 := rotGap n gap v2
  let a1 : Int := (r1 : Int) - (r0 : Int)
  let a2 : Int := (r2 : Int) - (r0 : Int)
  have hsh : ∀ x y : Int, intClose (x - r0) (y - r0) = intClose x y := fun x y => by
    unfold intClose; congr 2; omega
  have hconn : isConnInt3 0 a1 a2 = true := by
    unfold isConnInt3
    have e1 : intClose 0 a1 = cycleClose n ⟨0, by omega⟩ v1 := by
      rw [cycleClose_rotGap_iff n hn gap ⟨0, by omega⟩ v1 hg0 hg1]; simpa [a1, r0, r1] using hsh r0 r1
    have e2 : intClose 0 a2 = cycleClose n ⟨0, by omega⟩ v2 := by
      rw [cycleClose_rotGap_iff n hn gap ⟨0, by omega⟩ v2 hg0 hg2]; simpa [a2, r0, r2] using hsh r0 r2
    have e3 : intClose a1 a2 = cycleClose n v1 v2 := by
      rw [cycleClose_rotGap_iff n hn gap v1 v2 hg1 hg2]; simpa [a1, a2, r1, r2] using hsh r1 r2
    rw [e1, e2, e3]; exact hc
  have hdiam : Int.natAbs a1 ≤ 2 ∧ Int.natAbs a2 ≤ 2 ∧ Int.natAbs (a1 - a2) ≤ 2 := by
    unfold isConnInt3 conn3 intClose at hconn
    simp only [Bool.or_eq_true, Bool.and_eq_true, decide_eq_true_eq] at hconn; omega
  have hv1 : intToZMod n (by omega) a1 = v1 := by
    simpa [a1, r1, r0, zSub, Nat.sub_zero, Nat.add_mod_right, Nat.mod_eq_of_lt v1.isLt] using
      intToZMod_rotGap_diff n hn gap v1 ⟨0, by omega⟩
  have hv2 : intToZMod n (by omega) a2 = v2 := by
    simpa [a2, r2, r0, zSub, Nat.sub_zero, Nat.add_mod_right, Nat.mod_eq_of_lt v2.isLt] using
      intToZMod_rotGap_diff n hn gap v2 ⟨0, by omega⟩
  exact ⟨a1, a2, by simp [validLift3, hconn, hdiam], hv1, hv2⟩

theorem lift3_unique_1d (n : Nat) (hn : 5 ≤ n) (a1 a2 b1 b2 : Int)
    (hva : validLift3 a1 a2 = true) (hvb : validLift3 b1 b2 = true)
    (h1 : intToZMod n (by omega) a1 = intToZMod n (by omega) b1)
    (h2 : intToZMod n (by omega) a2 = intToZMod n (by omega) b2) :
    a1 = b1 ∧ a2 = b2 := by
  unfold validLift3 at hva hvb
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hva hvb
  exact ⟨(intToZMod_eq_iff n hn a1 b1 (by omega)).mp h1,
         (intToZMod_eq_iff n hn a2 b2 (by omega)).mp h2⟩

theorem lift4_exists_1d (n : Nat) (hn : 5 ≤ n) (v1 v2 v3 : Fin n)
    (hc : connFin4 n (by omega) v1 v2 v3 = true) :
    ∃ a1 a2 a3 : Int, validLift4 a1 a2 a3 = true ∧
      intToZMod n (by omega) a1 = v1 ∧ intToZMod n (by omega) a2 = v2 ∧ intToZMod n (by omega) a3 = v3 := by
  rcases exists_gap_fin4 n hn ⟨0, by omega⟩ v1 v2 v3 with ⟨gap, hg0, hg1, hg2, hg3⟩
  let r0 := rotGap n gap ⟨0, by omega⟩
  let r1 := rotGap n gap v1
  let r2 := rotGap n gap v2
  let r3 := rotGap n gap v3
  let a1 : Int := (r1 : Int) - (r0 : Int)
  let a2 : Int := (r2 : Int) - (r0 : Int)
  let a3 : Int := (r3 : Int) - (r0 : Int)
  have hsh : ∀ x y : Int, intClose (x - r0) (y - r0) = intClose x y := fun x y => by
    unfold intClose; congr 2; omega
  have hconn : isConnInt4 0 a1 a2 a3 = true := by
    unfold isConnInt4
    have e01 : intClose 0 a1 = cycleClose n ⟨0, by omega⟩ v1 := by
      rw [cycleClose_rotGap_iff n hn gap ⟨0, by omega⟩ v1 hg0 hg1]; simpa [a1, r0, r1] using hsh r0 r1
    have e02 : intClose 0 a2 = cycleClose n ⟨0, by omega⟩ v2 := by
      rw [cycleClose_rotGap_iff n hn gap ⟨0, by omega⟩ v2 hg0 hg2]; simpa [a2, r0, r2] using hsh r0 r2
    have e03 : intClose 0 a3 = cycleClose n ⟨0, by omega⟩ v3 := by
      rw [cycleClose_rotGap_iff n hn gap ⟨0, by omega⟩ v3 hg0 hg3]; simpa [a3, r0, r3] using hsh r0 r3
    have e12 : intClose a1 a2 = cycleClose n v1 v2 := by
      rw [cycleClose_rotGap_iff n hn gap v1 v2 hg1 hg2]; simpa [a1, a2, r1, r2] using hsh r1 r2
    have e13 : intClose a1 a3 = cycleClose n v1 v3 := by
      rw [cycleClose_rotGap_iff n hn gap v1 v3 hg1 hg3]; simpa [a1, a3, r1, r3] using hsh r1 r3
    have e23 : intClose a2 a3 = cycleClose n v2 v3 := by
      rw [cycleClose_rotGap_iff n hn gap v2 v3 hg2 hg3]; simpa [a2, a3, r2, r3] using hsh r2 r3
    rw [e01, e02, e03, e12, e13, e23]; exact hc
  have hconn_r : conn4 (decide (Int.natAbs ((r0 : Int) - r1) ≤ 1))
                       (decide (Int.natAbs ((r0 : Int) - r2) ≤ 1))
                       (decide (Int.natAbs ((r0 : Int) - r3) ≤ 1))
                       (decide (Int.natAbs ((r1 : Int) - r2) ≤ 1))
                       (decide (Int.natAbs ((r1 : Int) - r3) ≤ 1))
                       (decide (Int.natAbs ((r2 : Int) - r3) ≤ 1)) = true := by
    unfold isConnInt4 intClose at hconn
    have h0 : ∀ x : Int, Int.natAbs (0 - (x - (r0 : Int))) = Int.natAbs ((r0 : Int) - x) :=
      fun x => by congr 1; omega
    have heq : ∀ x y : Int, Int.natAbs ((x - (r0 : Int)) - (y - (r0 : Int))) = Int.natAbs (x - y) :=
      fun x y => by congr 1; omega
    change conn4 (decide (Int.natAbs (0 - ((r1 : Int) - (r0 : Int))) ≤ 1))
                 (decide (Int.natAbs (0 - ((r2 : Int) - (r0 : Int))) ≤ 1))
                 (decide (Int.natAbs (0 - ((r3 : Int) - (r0 : Int))) ≤ 1))
                 (decide (Int.natAbs (((r1 : Int) - (r0 : Int)) - ((r2 : Int) - (r0 : Int))) ≤ 1))
                 (decide (Int.natAbs (((r1 : Int) - (r0 : Int)) - ((r3 : Int) - (r0 : Int))) ≤ 1))
                 (decide (Int.natAbs (((r2 : Int) - (r0 : Int)) - ((r3 : Int) - (r0 : Int))) ≤ 1)) = true at hconn
    rw [h0 r1, h0 r2, h0 r3, heq r1 r2, heq r1 r3, heq r2 r3] at hconn
    exact hconn
  have hdiam := connected_diam_le_3 r0 r1 r2 r3 hconn_r
  have hv1 : intToZMod n (by omega) a1 = v1 := by
    simpa [a1, r1, r0, zSub, Nat.sub_zero, Nat.add_mod_right, Nat.mod_eq_of_lt v1.isLt] using
      intToZMod_rotGap_diff n hn gap v1 ⟨0, by omega⟩
  have hv2 : intToZMod n (by omega) a2 = v2 := by
    simpa [a2, r2, r0, zSub, Nat.sub_zero, Nat.add_mod_right, Nat.mod_eq_of_lt v2.isLt] using
      intToZMod_rotGap_diff n hn gap v2 ⟨0, by omega⟩
  have hv3 : intToZMod n (by omega) a3 = v3 := by
    simpa [a3, r3, r0, zSub, Nat.sub_zero, Nat.add_mod_right, Nat.mod_eq_of_lt v3.isLt] using
      intToZMod_rotGap_diff n hn gap v3 ⟨0, by omega⟩
  exact ⟨a1, a2, a3, by
    unfold validLift4; simp only [Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨hconn, by omega, by omega, by omega, by omega, by omega, by omega⟩, hv1, hv2, hv3⟩

theorem lift4_unique_1d (n : Nat) (hn : 5 ≤ n) (a1 a2 a3 b1 b2 b3 : Int)
    (hva : validLift4 a1 a2 a3 = true) (hvb : validLift4 b1 b2 b3 = true)
    (h1 : intToZMod n (by omega) a1 = intToZMod n (by omega) b1)
    (h2 : intToZMod n (by omega) a2 = intToZMod n (by omega) b2)
    (h3 : intToZMod n (by omega) a3 = intToZMod n (by omega) b3) :
    a1 = b1 ∧ a2 = b2 ∧ a3 = b3 := by
  unfold validLift4 at hva hvb
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hva hvb
  have ⟨hca, hda1, hda2, hda3, hda12, hda13, hda23⟩ := hva
  have ⟨_, hdb1, hdb2, hdb3, hdb12, hdb13, hdb23⟩ := hvb
  have hcl_eq : ∀ (x y x' y' : Int),
      Int.natAbs (x - y) ≤ 3 → Int.natAbs (x' - y') ≤ 3 →
      intToZMod n (by omega) x = intToZMod n (by omega) x' →
      intToZMod n (by omega) y = intToZMod n (by omega) y' →
      intClose x y = intClose x' y' := fun x y x' y' hd hd' hx hy => by
    rw [← intToZMod_close_iff n hn x y hd, ← intToZMod_close_iff n hn x' y' hd', hx, hy]
  have hc01 := hcl_eq 0 a1 0 b1 (by omega) (by omega) rfl h1
  have hc02 := hcl_eq 0 a2 0 b2 (by omega) (by omega) rfl h2
  have hc03 := hcl_eq 0 a3 0 b3 (by omega) (by omega) rfl h3
  have hc12 := hcl_eq a1 a2 b1 b2 hda12 hdb12 h1 h2
  have hc13 := hcl_eq a1 a3 b1 b3 hda13 hdb13 h1 h3
  have hc23 := hcl_eq a2 a3 b2 b3 hda23 hdb23 h2 h3
  have hstep : ∀ (u1 u2 v1 v2 : Int), u1 = v1 →
      intToZMod n (by omega) u2 = intToZMod n (by omega) v2 →
      intClose u1 u2 = true → intClose v1 v2 = true → u2 = v2 := by
    intro u1 u2 v1 v2 heq hm hu hv
    subst heq; unfold intClose at hu hv; simp only [decide_eq_true_eq] at hu hv
    exact (intToZMod_eq_iff n hn u2 v2 (by omega)).mp hm
  have hsym : ∀ x y : Int, intClose x y = intClose y x := fun x y => by unfold intClose; congr 2; omega
  exact conn4_propagate hca
    (fun ha => hstep 0 a1 0 b1 rfl h1 ha (hc01 ▸ ha))
    (fun ha => hstep 0 a2 0 b2 rfl h2 ha (hc02 ▸ ha))
    (fun ha => hstep 0 a3 0 b3 rfl h3 ha (hc03 ▸ ha))
    (fun ha he => hstep a1 a2 b1 b2 he h2 ha (hc12 ▸ ha))
    (fun ha he => hstep a2 a1 b2 b1 he h1 (hsym a1 a2 ▸ ha) (hsym b1 b2 ▸ (hc12 ▸ ha)))
    (fun ha he => hstep a1 a3 b1 b3 he h3 ha (hc13 ▸ ha))
    (fun ha he => hstep a3 a1 b3 b1 he h1 (hsym a1 a3 ▸ ha) (hsym b1 b3 ▸ (hc13 ▸ ha)))
    (fun ha he => hstep a2 a3 b2 b3 he h3 ha (hc23 ▸ ha))
    (fun ha he => hstep a3 a2 b3 b2 he h2 (hsym a2 a3 ▸ ha) (hsym b2 b3 ▸ (hc23 ▸ ha)))

def validLifts3List : List (Int × Int) :=
  ((intBox 2).flatMap fun a1 => (intBox 2).map fun a2 => (a1, a2)).filter fun p => validLift3 p.1 p.2

def validLifts4List : List (Int × Int × Int) :=
  ((intBox 3).flatMap fun a1 => (intBox 3).flatMap fun a2 => (intBox 3).map fun a3 => (a1, a2, a3)).filter
    fun p => validLift4 p.1 p.2.1 p.2.2

theorem validLifts3List_nodup : validLifts3List.Nodup :=
  nodup_filter _ <| nodup_flatMap (intBox_nodup 2)
    (fun _ _ => nodup_map_of_inj (intBox_nodup 2) (fun _ _ _ _ h => congrArg Prod.snd h))
    (fun _ _ _ _ hxy _ hz1 hz2 => by
      rcases List.mem_map.mp hz1 with ⟨_, _, rfl⟩
      rcases List.mem_map.mp hz2 with ⟨_, _, h⟩
      exact hxy (congrArg Prod.fst h).symm)

theorem validLifts3List_mem (a1 a2 : Int) : (a1, a2) ∈ validLifts3List ↔ validLift3 a1 a2 = true := by
  unfold validLifts3List; simp only [List.mem_filter, List.mem_flatMap, List.mem_map]
  refine ⟨And.right, fun hv => ?_⟩
  have hb : Int.natAbs a1 ≤ 2 ∧ Int.natAbs a2 ≤ 2 := by
    unfold validLift3 at hv; simp only [Bool.and_eq_true, decide_eq_true_eq] at hv; exact ⟨hv.2.1, hv.2.2.1⟩
  exact ⟨⟨a1, (intBox_mem 2 a1).mpr (by omega), a2, (intBox_mem 2 a2).mpr (by omega), rfl⟩, hv⟩

theorem validLifts4List_nodup : validLifts4List.Nodup :=
  nodup_filter _ <| nodup_flatMap (intBox_nodup 3)
    (fun _ _ => nodup_flatMap (intBox_nodup 3)
      (fun _ _ => nodup_map_of_inj (intBox_nodup 3) (fun _ _ _ _ h => congrArg (fun p => p.2.2) h))
      (fun _ _ _ _ hxy _ hz1 hz2 => by
        rcases List.mem_map.mp hz1 with ⟨_, _, rfl⟩
        rcases List.mem_map.mp hz2 with ⟨_, _, h⟩
        exact hxy (congrArg (fun p => p.2.1) h).symm))
    (fun _ _ _ _ hxy _ hz1 hz2 => by
      rcases List.mem_flatMap.mp hz1 with ⟨_, _, hm1⟩; rcases List.mem_map.mp hm1 with ⟨_, _, rfl⟩
      rcases List.mem_flatMap.mp hz2 with ⟨_, _, hm2⟩; rcases List.mem_map.mp hm2 with ⟨_, _, h⟩
      exact hxy (congrArg Prod.fst h).symm)

theorem validLifts4List_mem (a1 a2 a3 : Int) :
    (a1, a2, a3) ∈ validLifts4List ↔ validLift4 a1 a2 a3 = true := by
  unfold validLifts4List; simp only [List.mem_filter, List.mem_flatMap, List.mem_map]
  refine ⟨And.right, fun hv => ?_⟩
  have hb : Int.natAbs a1 ≤ 3 ∧ Int.natAbs a2 ≤ 3 ∧ Int.natAbs a3 ≤ 3 := by
    unfold validLift4 at hv; simp only [Bool.and_eq_true, decide_eq_true_eq] at hv
    exact ⟨hv.2.1, hv.2.2.1, hv.2.2.2.1⟩
  exact ⟨⟨a1, (intBox_mem 3 a1).mpr (by omega), a2, (intBox_mem 3 a2).mpr (by omega),
          a3, (intBox_mem 3 a3).mpr (by omega), rfl⟩, hv⟩

def allLifts3 : (d : Nat) → List (Vec Int d × Vec Int d)
  | 0 => [(PUnit.unit, PUnit.unit)]
  | d + 1 => validLifts3List.flatMap fun (a1, a2) => (allLifts3 d).map fun (r1, r2) => ((a1, r1), (a2, r2))

def allLifts4 : (d : Nat) → List (Vec Int d × Vec Int d × Vec Int d)
  | 0 => [(PUnit.unit, PUnit.unit, PUnit.unit)]
  | d + 1 => validLifts4List.flatMap fun (a1, a2, a3) =>
      (allLifts4 d).map fun (r1, r2, r3) => ((a1, r1), (a2, r2), (a3, r3))

theorem allLifts3_nodup (d : Nat) : (allLifts3 d).Nodup := by
  induction d with
  | zero => exact nodup_singleton' _
  | succ _ ih =>
    unfold allLifts3
    refine nodup_flatMap validLifts3List_nodup ?_ ?_
    · intro ⟨_, _⟩ _; exact nodup_map_of_inj ih fun ⟨_, _⟩ _ ⟨_, _⟩ _ h => by
        have h1 := congrArg (fun p => p.1.2) h; have h2 := congrArg (fun p => p.2.2) h
        subst h1; subst h2; rfl
    · intro ⟨_, _⟩ _ ⟨_, _⟩ _ hne _ hz1 hz2
      rcases List.mem_map.mp hz1 with ⟨⟨_, _⟩, _, rfl⟩
      rcases List.mem_map.mp hz2 with ⟨⟨_, _⟩, _, h⟩
      have h1 := congrArg (fun p => p.1.1) h; have h2 := congrArg (fun p => p.2.1) h
      exact hne (by subst h1; subst h2; rfl)

theorem allLifts4_nodup (d : Nat) : (allLifts4 d).Nodup := by
  induction d with
  | zero => exact nodup_singleton' _
  | succ _ ih =>
    unfold allLifts4
    refine nodup_flatMap validLifts4List_nodup ?_ ?_
    · intro ⟨_, _, _⟩ _; exact nodup_map_of_inj ih fun ⟨_, _, _⟩ _ ⟨_, _, _⟩ _ h => by
        have h1 := congrArg (fun p => p.1.2) h; have h2 := congrArg (fun p => p.2.1.2) h
        have h3 := congrArg (fun p => p.2.2.2) h; subst h1; subst h2; subst h3; rfl
    · intro ⟨_, _, _⟩ _ ⟨_, _, _⟩ _ hne _ hz1 hz2
      rcases List.mem_map.mp hz1 with ⟨⟨_, _, _⟩, _, rfl⟩
      rcases List.mem_map.mp hz2 with ⟨⟨_, _, _⟩, _, h⟩
      have h1 := congrArg (fun p => p.1.1) h; have h2 := congrArg (fun p => p.2.1.1) h
      have h3 := congrArg (fun p => p.2.2.1) h
      exact hne (by subst h1; subst h2; subst h3; rfl)

def allCoordConn3 (n : Nat) (hn : 0 < n) : {d : Nat} → Vec (Fin n) d → Vec (Fin n) d → Bool
  | 0, _, _ => true
  | _ + 1, (a1, r1), (a2, r2) => connFin3 n hn a1 a2 && allCoordConn3 n hn r1 r2

def allCoordConn4 (n : Nat) (hn : 0 < n) :
    {d : Nat} → Vec (Fin n) d → Vec (Fin n) d → Vec (Fin n) d → Bool
  | 0, _, _, _ => true
  | _ + 1, (a1, r1), (a2, r2), (a3, r3) => connFin4 n hn a1 a2 a3 && allCoordConn4 n hn r1 r2 r3

def allCoordValid3 : {d : Nat} → Vec Int d → Vec Int d → Bool
  | 0, _, _ => true
  | _ + 1, (a1, r1), (a2, r2) => validLift3 a1 a2 && allCoordValid3 r1 r2

def allCoordValid4 : {d : Nat} → Vec Int d → Vec Int d → Vec Int d → Bool
  | 0, _, _, _ => true
  | _ + 1, (a1, r1), (a2, r2), (a3, r3) => validLift4 a1 a2 a3 && allCoordValid4 r1 r2 r3

theorem allLifts3_mem {d : Nat} (g1 g2 : Vec Int d) :
    (g1, g2) ∈ allLifts3 d ↔ allCoordValid3 g1 g2 = true := by
  induction d with
  | zero => rcases g1 with ⟨⟩; rcases g2 with ⟨⟩; simp [allLifts3, allCoordValid3]
  | succ _ ih =>
    rcases g1 with ⟨a1, r1⟩; rcases g2 with ⟨a2, r2⟩
    unfold allLifts3 allCoordValid3
    simp only [List.mem_flatMap, List.mem_map, Bool.and_eq_true]
    constructor
    · rintro ⟨⟨x1, x2⟩, hx, ⟨s1, s2⟩, hs, heq⟩
      have h1 := congrArg (fun p => p.1.1) heq; have h2 := congrArg (fun p => p.2.1) heq
      have h3 := congrArg (fun p => p.1.2) heq; have h4 := congrArg (fun p => p.2.2) heq
      subst h1; subst h2; subst h3; subst h4
      exact ⟨(validLifts3List_mem x1 x2).mp hx, (ih s1 s2).mp hs⟩
    · rintro ⟨ha, hr⟩
      exact ⟨(a1, a2), (validLifts3List_mem a1 a2).mpr ha, (r1, r2), (ih r1 r2).mpr hr, rfl⟩

theorem allLifts4_mem {d : Nat} (g1 g2 g3 : Vec Int d) :
    (g1, g2, g3) ∈ allLifts4 d ↔ allCoordValid4 g1 g2 g3 = true := by
  induction d with
  | zero => rcases g1 with ⟨⟩; rcases g2 with ⟨⟩; rcases g3 with ⟨⟩; simp [allLifts4, allCoordValid4]
  | succ _ ih =>
    rcases g1 with ⟨a1, r1⟩; rcases g2 with ⟨a2, r2⟩; rcases g3 with ⟨a3, r3⟩
    unfold allLifts4 allCoordValid4
    simp only [List.mem_flatMap, List.mem_map, Bool.and_eq_true]
    constructor
    · rintro ⟨⟨x1, x2, x3⟩, hx, ⟨s1, s2, s3⟩, hs, heq⟩
      have h1 := congrArg (fun p => p.1.1) heq; have h2 := congrArg (fun p => p.2.1.1) heq
      have h3 := congrArg (fun p => p.2.2.1) heq; have h4 := congrArg (fun p => p.1.2) heq
      have h5 := congrArg (fun p => p.2.1.2) heq; have h6 := congrArg (fun p => p.2.2.2) heq
      subst h1; subst h2; subst h3; subst h4; subst h5; subst h6
      exact ⟨(validLifts4List_mem x1 x2 x3).mp hx, (ih s1 s2 s3).mp hs⟩
    · rintro ⟨ha, hr⟩
      exact ⟨(a1, a2, a3), (validLifts4List_mem a1 a2 a3).mpr ha,
             (r1, r2, r3), (ih r1 r2 r3).mpr hr, rfl⟩

/-- Universal `n`-independent integer lift sums for `k = 3` and `k = 4`. -/
def universalUrsell3 (d : Nat) : Int :=
  sumMapInt (allLifts3 d) fun (g1, g2) =>
    ursell3 (strongCloseInt (vecIntZero d) g1) (strongCloseInt (vecIntZero d) g2) (strongCloseInt g1 g2)

def universalUrsell4 (d : Nat) : Int :=
  sumMapInt (allLifts4 d) fun (g1, g2, g3) =>
    ursell4 (strongCloseInt (vecIntZero d) g1) (strongCloseInt (vecIntZero d) g2)
            (strongCloseInt (vecIntZero d) g3) (strongCloseInt g1 g2)
            (strongCloseInt g1 g3) (strongCloseInt g2 g3)

private theorem zero_eq_intToZMod (n : Nat) (hn : 0 < n) :
    (⟨0, hn⟩ : Fin n) = intToZMod n hn 0 := by apply Fin.ext; simp [intToZMod]

theorem strongClose_vecIntToZMod_of_valid3 (n : Nat) (hn : 5 ≤ n) {d : Nat}
    (g1 g2 : Vec Int d) (hv : allCoordValid3 g1 g2 = true) :
    strongClose n (vecZero n (by omega) d) (vecIntToZMod n (by omega) g1) =
      strongCloseInt (vecIntZero d) g1 ∧
    strongClose n (vecZero n (by omega) d) (vecIntToZMod n (by omega) g2) =
      strongCloseInt (vecIntZero d) g2 ∧
    strongClose n (vecIntToZMod n (by omega) g1) (vecIntToZMod n (by omega) g2) =
      strongCloseInt g1 g2 := by
  induction d with
  | zero => exact ⟨rfl, rfl, rfl⟩
  | succ _ ih =>
    rcases g1 with ⟨a1, r1⟩; rcases g2 with ⟨a2, r2⟩
    simp only [allCoordValid3, Bool.and_eq_true] at hv
    have hb : Int.natAbs a1 ≤ 2 ∧ Int.natAbs a2 ≤ 2 ∧ Int.natAbs (a1 - a2) ≤ 2 := by
      have := hv.1; unfold validLift3 at this; simp only [Bool.and_eq_true, decide_eq_true_eq] at this; exact this.2
    have ⟨ih1, ih2, ih3⟩ := ih r1 r2 hv.2
    refine ⟨?_, ?_, ?_⟩
    · simp only [vecZero, vecIntToZMod, vecIntZero, strongClose, strongCloseInt, ih1, zero_eq_intToZMod]
      rw [intToZMod_close_iff n hn 0 a1 (by omega)]
    · simp only [vecZero, vecIntToZMod, vecIntZero, strongClose, strongCloseInt, ih2, zero_eq_intToZMod]
      rw [intToZMod_close_iff n hn 0 a2 (by omega)]
    · simp only [vecIntToZMod, strongClose, strongCloseInt, ih3]
      rw [intToZMod_close_iff n hn a1 a2 (by omega)]

theorem strongClose_vecIntToZMod_of_valid4 (n : Nat) (hn : 5 ≤ n) {d : Nat}
    (g1 g2 g3 : Vec Int d) (hv : allCoordValid4 g1 g2 g3 = true) :
    strongClose n (vecZero n (by omega) d) (vecIntToZMod n (by omega) g1) =
      strongCloseInt (vecIntZero d) g1 ∧
    strongClose n (vecZero n (by omega) d) (vecIntToZMod n (by omega) g2) =
      strongCloseInt (vecIntZero d) g2 ∧
    strongClose n (vecZero n (by omega) d) (vecIntToZMod n (by omega) g3) =
      strongCloseInt (vecIntZero d) g3 ∧
    strongClose n (vecIntToZMod n (by omega) g1) (vecIntToZMod n (by omega) g2) =
      strongCloseInt g1 g2 ∧
    strongClose n (vecIntToZMod n (by omega) g1) (vecIntToZMod n (by omega) g3) =
      strongCloseInt g1 g3 ∧
    strongClose n (vecIntToZMod n (by omega) g2) (vecIntToZMod n (by omega) g3) =
      strongCloseInt g2 g3 := by
  induction d with
  | zero => exact ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
  | succ _ ih =>
    rcases g1 with ⟨a1, r1⟩; rcases g2 with ⟨a2, r2⟩; rcases g3 with ⟨a3, r3⟩
    simp only [allCoordValid4, Bool.and_eq_true] at hv
    have hb : Int.natAbs a1 ≤ 3 ∧ Int.natAbs a2 ≤ 3 ∧ Int.natAbs a3 ≤ 3 ∧
               Int.natAbs (a1 - a2) ≤ 3 ∧ Int.natAbs (a1 - a3) ≤ 3 ∧ Int.natAbs (a2 - a3) ≤ 3 := by
      have := hv.1; unfold validLift4 at this; simp only [Bool.and_eq_true, decide_eq_true_eq] at this; exact this.2
    have ⟨ih01, ih02, ih03, ih12, ih13, ih23⟩ := ih r1 r2 r3 hv.2
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · simp only [vecZero, vecIntToZMod, vecIntZero, strongClose, strongCloseInt, ih01, zero_eq_intToZMod]
      rw [intToZMod_close_iff n hn 0 a1 (by omega)]
    · simp only [vecZero, vecIntToZMod, vecIntZero, strongClose, strongCloseInt, ih02, zero_eq_intToZMod]
      rw [intToZMod_close_iff n hn 0 a2 (by omega)]
    · simp only [vecZero, vecIntToZMod, vecIntZero, strongClose, strongCloseInt, ih03, zero_eq_intToZMod]
      rw [intToZMod_close_iff n hn 0 a3 (by omega)]
    · simp only [vecIntToZMod, strongClose, strongCloseInt, ih12]
      rw [intToZMod_close_iff n hn a1 a2 (by omega)]
    · simp only [vecIntToZMod, strongClose, strongCloseInt, ih13]
      rw [intToZMod_close_iff n hn a1 a3 (by omega)]
    · simp only [vecIntToZMod, strongClose, strongCloseInt, ih23]
      rw [intToZMod_close_iff n hn a2 a3 (by omega)]

/-- Main Theorem (`k = 3`): for ALL `n ≥ 5` and ALL `d : Nat`,
    `rootedUrsell3 n d = universalUrsell3 d`. -/
theorem rootedUrsell3_eq_universal (n : Nat) (hn : 5 ≤ n) (d : Nat) :
    rootedUrsell3 n (by omega) d = universalUrsell3 d := by
  let allPairs := (allVec n d).flatMap fun v1 => (allVec n d).map fun v2 => (v1, v2)
  let connPairs := allPairs.filter fun p => allCoordConn3 n (by omega) p.1 p.2
  let f3 (p : Vec (Fin n) d × Vec (Fin n) d) : Int :=
    ursell3 (strongClose n (vecZero n (by omega) d) p.1)
            (strongClose n (vecZero n (by omega) d) p.2)
            (strongClose n p.1 p.2)
  have hflat : rootedUrsell3 n (by omega) d = sumMapInt allPairs f3 := by
    unfold rootedUrsell3 allPairs; rw [sumMapInt_flatMap]
    refine sumMapInt_congr fun v1 _ => ?_
    rw [sumMapInt_map]
  have hall_c3 : ∀ {k : Nat} (u1 u2 : Vec (Fin n) k),
      conn3 (strongClose n (vecZero n (by omega) k) u1)
            (strongClose n (vecZero n (by omega) k) u2)
            (strongClose n u1 u2) = true →
      allCoordConn3 n (by omega) u1 u2 = true := by
    intro k; induction k with
    | zero => intro _ _ _; rfl
    | succ _ ihk =>
      intro ⟨a1, r1⟩ ⟨a2, r2⟩ hk
      have ⟨hh, ht⟩ := conn3_and_mono _ _ _ _ _ _ hk
      simp [allCoordConn3, connFin3, hh, ihk r1 r2 ht]
  have hfilt : sumMapInt allPairs f3 = sumMapInt connPairs f3 := by
    have hsp : ∀ l : List (Vec (Fin n) d × Vec (Fin n) d),
        sumMapInt l f3 = sumMapInt (l.filter fun p => allCoordConn3 n (by omega) p.1 p.2) f3 := by
      intro l; induction l with
      | nil => rfl
      | cons p _ ih =>
        cases hp : allCoordConn3 n (by omega) p.1 p.2
        · have hz : f3 p = 0 := ursell3_eq_zero_of_not_conn _ _ _ <| by
            cases hc : conn3 _ _ _
            · rfl
            · exact absurd (hall_c3 p.1 p.2 hc) (by simp [hp])
          simp [sumMapInt, hp, hz, ih]
        · simp [sumMapInt, hp, ih]
    exact hsp allPairs
  have hnd : connPairs.Nodup := nodup_filter _ <| nodup_flatMap (allVec_nodup n d)
    (fun _ _ => nodup_map_of_inj (allVec_nodup n d) (fun _ _ _ _ h => congrArg Prod.snd h))
    (fun _ _ _ _ hxy _ hz1 hz2 => by
      rcases List.mem_map.mp hz1 with ⟨_, _, rfl⟩
      rcases List.mem_map.mp hz2 with ⟨_, _, h⟩
      exact hxy (congrArg Prod.fst h).symm)
  rw [hflat, hfilt]; unfold universalUrsell3; symm
  refine sumMapInt_bij (allLifts3_nodup d) hnd
    (fun (g1, g2) => (vecIntToZMod n (by omega) g1, vecIntToZMod n (by omega) g2))
    _ f3 ?_ ?_ ?_ ?_
  · intro ⟨g1, g2⟩ hg
    have hv := (allLifts3_mem g1 g2).mp hg
    refine List.mem_filter.mpr
      ⟨List.mem_flatMap.mpr ⟨_, allVec_mem n _, List.mem_map.mpr ⟨_, allVec_mem n _, rfl⟩⟩, ?_⟩
    have hmem_conn : ∀ {k : Nat} (u1 u2 : Vec Int k),
        allCoordValid3 u1 u2 = true →
        allCoordConn3 n (by omega) (vecIntToZMod n (by omega) u1) (vecIntToZMod n (by omega) u2) = true := by
      intro k; induction k with
      | zero => intro _ _ _; rfl
      | succ _ ihk =>
        intro ⟨a1, r1⟩ ⟨a2, r2⟩ hvk
        simp only [allCoordValid3, Bool.and_eq_true] at hvk
        have hvl := hvk.1; unfold validLift3 at hvl; simp only [Bool.and_eq_true, decide_eq_true_eq] at hvl
        have hhead : connFin3 n (by omega) (intToZMod n (by omega) a1) (intToZMod n (by omega) a2) = true := by
          unfold connFin3; rw [zero_eq_intToZMod,
            intToZMod_close_iff n hn 0 a1 (by omega),
            intToZMod_close_iff n hn 0 a2 (by omega),
            intToZMod_close_iff n hn a1 a2 (by omega)]
          exact hvl.1
        simp [allCoordConn3, vecIntToZMod, hhead, ihk r1 r2 hvk.2]
    exact hmem_conn g1 g2 hv
  · intro ⟨g1, g2⟩ hg ⟨h1, h2⟩ hh heq
    have hvg := (allLifts3_mem g1 g2).mp hg
    have hvh := (allLifts3_mem h1 h2).mp hh
    have hu : ∀ {k : Nat} (u1 u2 w1 w2 : Vec Int k),
        allCoordValid3 u1 u2 = true → allCoordValid3 w1 w2 = true →
        vecIntToZMod n (by omega) u1 = vecIntToZMod n (by omega) w1 →
        vecIntToZMod n (by omega) u2 = vecIntToZMod n (by omega) w2 →
        u1 = w1 ∧ u2 = w2 := by
      intro k; induction k with
      | zero => intro _ _ _ _ _ _ _ _; exact ⟨rfl, rfl⟩
      | succ _ ihk =>
        intro ⟨a1, r1⟩ ⟨a2, r2⟩ ⟨b1, s1⟩ ⟨b2, s2⟩ hv1 hv2 hm1 hm2
        simp only [allCoordValid3, Bool.and_eq_true] at hv1 hv2
        have ⟨ea1, ea2⟩ := lift3_unique_1d n hn a1 a2 b1 b2 hv1.1 hv2.1
          (congrArg Prod.fst hm1) (congrArg Prod.fst hm2)
        have ⟨er1, er2⟩ := ihk r1 r2 s1 s2 hv1.2 hv2.2 (congrArg Prod.snd hm1) (congrArg Prod.snd hm2)
        subst ea1; subst ea2; subst er1; subst er2; exact ⟨rfl, rfl⟩
    have ⟨e1, e2⟩ := hu g1 g2 h1 h2 hvg hvh (congrArg Prod.fst heq) (congrArg Prod.snd heq)
    subst e1; subst e2; rfl
  · intro ⟨v1, v2⟩ hv
    have hc := (List.mem_filter.mp hv).2
    have hex : ∀ {k : Nat} (u1 u2 : Vec (Fin n) k),
        allCoordConn3 n (by omega) u1 u2 = true →
        ∃ g1 g2 : Vec Int k, allCoordValid3 g1 g2 = true ∧
          vecIntToZMod n (by omega) g1 = u1 ∧ vecIntToZMod n (by omega) g2 = u2 := by
      intro k; induction k with
      | zero => intro _ _ _; exact ⟨PUnit.unit, PUnit.unit, rfl, rfl, rfl⟩
      | succ _ ihk =>
        intro ⟨x1, r1⟩ ⟨x2, r2⟩ hk
        simp only [allCoordConn3, Bool.and_eq_true] at hk
        rcases lift3_exists_1d n hn x1 x2 hk.1 with ⟨a1, a2, hva, ha1, ha2⟩
        rcases ihk r1 r2 hk.2 with ⟨g1, g2, hvg, hg1, hg2⟩
        exact ⟨(a1, g1), (a2, g2), by simp [allCoordValid3, hva, hvg],
          by simp [vecIntToZMod, ha1, hg1], by simp [vecIntToZMod, ha2, hg2]⟩
    rcases hex v1 v2 hc with ⟨g1, g2, hvg, hg1, hg2⟩
    exact ⟨(g1, g2), (allLifts3_mem g1 g2).mpr hvg, by simp [hg1, hg2]⟩
  · intro ⟨g1, g2⟩ hg
    have ⟨h01, h02, h12⟩ := strongClose_vecIntToZMod_of_valid3 n hn g1 g2 ((allLifts3_mem g1 g2).mp hg)
    simp [f3, h01, h02, h12]

/-- Main Theorem (`k = 4`): for ALL `n ≥ 5` and ALL `d : Nat`,
    `rootedUrsell4 n d = universalUrsell4 d`. -/
theorem rootedUrsell4_eq_universal (n : Nat) (hn : 5 ≤ n) (d : Nat) :
    rootedUrsell4 n (by omega) d = universalUrsell4 d := by
  let allTriples := (allVec n d).flatMap fun v1 => (allVec n d).flatMap fun v2 =>
    (allVec n d).map fun v3 => (v1, v2, v3)
  let connTriples := allTriples.filter fun p => allCoordConn4 n (by omega) p.1 p.2.1 p.2.2
  let f4 (p : Vec (Fin n) d × Vec (Fin n) d × Vec (Fin n) d) : Int :=
    ursell4 (strongClose n (vecZero n (by omega) d) p.1)
            (strongClose n (vecZero n (by omega) d) p.2.1)
            (strongClose n (vecZero n (by omega) d) p.2.2)
            (strongClose n p.1 p.2.1) (strongClose n p.1 p.2.2) (strongClose n p.2.1 p.2.2)
  have hflat : rootedUrsell4 n (by omega) d = sumMapInt allTriples f4 := by
    unfold rootedUrsell4 allTriples; rw [sumMapInt_flatMap]
    refine sumMapInt_congr fun v1 _ => ?_
    rw [sumMapInt_flatMap]
    refine sumMapInt_congr fun v2 _ => ?_
    rw [sumMapInt_map]
  have hall_c4 : ∀ {k : Nat} (u1 u2 u3 : Vec (Fin n) k),
      conn4 (strongClose n (vecZero n (by omega) k) u1)
            (strongClose n (vecZero n (by omega) k) u2)
            (strongClose n (vecZero n (by omega) k) u3)
            (strongClose n u1 u2) (strongClose n u1 u3) (strongClose n u2 u3) = true →
      allCoordConn4 n (by omega) u1 u2 u3 = true := by
    intro k; induction k with
    | zero => intro _ _ _ _; rfl
    | succ _ ihk =>
      intro ⟨a1, r1⟩ ⟨a2, r2⟩ ⟨a3, r3⟩ hk
      have ⟨hh, ht⟩ := conn4_and_mono _ _ _ _ _ _ _ _ _ _ _ _ hk
      simp [allCoordConn4, connFin4, hh, ihk r1 r2 r3 ht]
  have hfilt : sumMapInt allTriples f4 = sumMapInt connTriples f4 := by
    have hsp : ∀ l : List (Vec (Fin n) d × Vec (Fin n) d × Vec (Fin n) d),
        sumMapInt l f4 = sumMapInt (l.filter fun p => allCoordConn4 n (by omega) p.1 p.2.1 p.2.2) f4 := by
      intro l; induction l with
      | nil => rfl
      | cons p _ ih =>
        cases hp : allCoordConn4 n (by omega) p.1 p.2.1 p.2.2
        · have hz : f4 p = 0 := ursell4_eq_zero_of_not_conn _ _ _ _ _ _ <| by
            cases hc : conn4 _ _ _ _ _ _
            · rfl
            · exact absurd (hall_c4 p.1 p.2.1 p.2.2 hc) (by simp [hp])
          simp [sumMapInt, hp, hz, ih]
        · simp [sumMapInt, hp, ih]
    exact hsp allTriples
  have hnd : connTriples.Nodup := nodup_filter _ <| nodup_flatMap (allVec_nodup n d)
    (fun _ _ => nodup_flatMap (allVec_nodup n d)
      (fun _ _ => nodup_map_of_inj (allVec_nodup n d) (fun _ _ _ _ h => congrArg (fun p => p.2.2) h))
      (fun _ _ _ _ hxy _ hz1 hz2 => by
        rcases List.mem_map.mp hz1 with ⟨_, _, rfl⟩
        rcases List.mem_map.mp hz2 with ⟨_, _, h⟩
        exact hxy (congrArg (fun p => p.2.1) h).symm))
    (fun _ _ _ _ hxy _ hz1 hz2 => by
      rcases List.mem_flatMap.mp hz1 with ⟨_, _, hm1⟩; rcases List.mem_map.mp hm1 with ⟨_, _, rfl⟩
      rcases List.mem_flatMap.mp hz2 with ⟨_, _, hm2⟩; rcases List.mem_map.mp hm2 with ⟨_, _, h⟩
      exact hxy (congrArg Prod.fst h).symm)
  rw [hflat, hfilt]; unfold universalUrsell4; symm
  refine sumMapInt_bij (allLifts4_nodup d) hnd
    (fun (g1, g2, g3) => (vecIntToZMod n (by omega) g1, vecIntToZMod n (by omega) g2, vecIntToZMod n (by omega) g3))
    _ f4 ?_ ?_ ?_ ?_
  · intro ⟨g1, g2, g3⟩ hg
    have hv := (allLifts4_mem g1 g2 g3).mp hg
    refine List.mem_filter.mpr
      ⟨List.mem_flatMap.mpr ⟨_, allVec_mem n _,
        List.mem_flatMap.mpr ⟨_, allVec_mem n _, List.mem_map.mpr ⟨_, allVec_mem n _, rfl⟩⟩⟩, ?_⟩
    have hmem_conn : ∀ {k : Nat} (u1 u2 u3 : Vec Int k),
        allCoordValid4 u1 u2 u3 = true →
        allCoordConn4 n (by omega) (vecIntToZMod n (by omega) u1)
          (vecIntToZMod n (by omega) u2) (vecIntToZMod n (by omega) u3) = true := by
      intro k; induction k with
      | zero => intro _ _ _ _; rfl
      | succ _ ihk =>
        intro ⟨a1, r1⟩ ⟨a2, r2⟩ ⟨a3, r3⟩ hvk
        simp only [allCoordValid4, Bool.and_eq_true] at hvk
        have hvl := hvk.1; unfold validLift4 at hvl; simp only [Bool.and_eq_true, decide_eq_true_eq] at hvl
        have hhead : connFin4 n (by omega)
            (intToZMod n (by omega) a1) (intToZMod n (by omega) a2) (intToZMod n (by omega) a3) = true := by
          unfold connFin4; rw [zero_eq_intToZMod,
            intToZMod_close_iff n hn 0 a1 (by omega), intToZMod_close_iff n hn 0 a2 (by omega),
            intToZMod_close_iff n hn 0 a3 (by omega), intToZMod_close_iff n hn a1 a2 (by omega),
            intToZMod_close_iff n hn a1 a3 (by omega), intToZMod_close_iff n hn a2 a3 (by omega)]
          exact hvl.1
        simp [allCoordConn4, vecIntToZMod, hhead, ihk r1 r2 r3 hvk.2]
    exact hmem_conn g1 g2 g3 hv
  · intro ⟨g1, g2, g3⟩ hg ⟨h1, h2, h3⟩ hh heq
    have hvg := (allLifts4_mem g1 g2 g3).mp hg
    have hvh := (allLifts4_mem h1 h2 h3).mp hh
    have hu : ∀ {k : Nat} (u1 u2 u3 w1 w2 w3 : Vec Int k),
        allCoordValid4 u1 u2 u3 = true → allCoordValid4 w1 w2 w3 = true →
        vecIntToZMod n (by omega) u1 = vecIntToZMod n (by omega) w1 →
        vecIntToZMod n (by omega) u2 = vecIntToZMod n (by omega) w2 →
        vecIntToZMod n (by omega) u3 = vecIntToZMod n (by omega) w3 →
        u1 = w1 ∧ u2 = w2 ∧ u3 = w3 := by
      intro k; induction k with
      | zero => intro _ _ _ _ _ _ _ _ _ _ _; exact ⟨rfl, rfl, rfl⟩
      | succ _ ihk =>
        intro ⟨a1, r1⟩ ⟨a2, r2⟩ ⟨a3, r3⟩ ⟨b1, s1⟩ ⟨b2, s2⟩ ⟨b3, s3⟩ hv1 hv2 hm1 hm2 hm3
        simp only [allCoordValid4, Bool.and_eq_true] at hv1 hv2
        have ⟨ea1, ea2, ea3⟩ := lift4_unique_1d n hn a1 a2 a3 b1 b2 b3 hv1.1 hv2.1
          (congrArg Prod.fst hm1) (congrArg Prod.fst hm2) (congrArg Prod.fst hm3)
        have ⟨er1, er2, er3⟩ := ihk r1 r2 r3 s1 s2 s3 hv1.2 hv2.2
          (congrArg Prod.snd hm1) (congrArg Prod.snd hm2) (congrArg Prod.snd hm3)
        subst ea1; subst ea2; subst ea3; subst er1; subst er2; subst er3; exact ⟨rfl, rfl, rfl⟩
    have ⟨e1, e2, e3⟩ := hu g1 g2 g3 h1 h2 h3 hvg hvh
      (congrArg Prod.fst heq) (congrArg (fun p => p.2.1) heq) (congrArg (fun p => p.2.2) heq)
    subst e1; subst e2; subst e3; rfl
  · intro ⟨v1, v2, v3⟩ hv
    have hc := (List.mem_filter.mp hv).2
    have hex : ∀ {k : Nat} (u1 u2 u3 : Vec (Fin n) k),
        allCoordConn4 n (by omega) u1 u2 u3 = true →
        ∃ g1 g2 g3 : Vec Int k, allCoordValid4 g1 g2 g3 = true ∧
          vecIntToZMod n (by omega) g1 = u1 ∧ vecIntToZMod n (by omega) g2 = u2 ∧
          vecIntToZMod n (by omega) g3 = u3 := by
      intro k; induction k with
      | zero => intro _ _ _ _; exact ⟨PUnit.unit, PUnit.unit, PUnit.unit, rfl, rfl, rfl, rfl⟩
      | succ _ ihk =>
        intro ⟨x1, r1⟩ ⟨x2, r2⟩ ⟨x3, r3⟩ hk
        simp only [allCoordConn4, Bool.and_eq_true] at hk
        rcases lift4_exists_1d n hn x1 x2 x3 hk.1 with ⟨a1, a2, a3, hva, ha1, ha2, ha3⟩
        rcases ihk r1 r2 r3 hk.2 with ⟨g1, g2, g3, hvg, hg1, hg2, hg3⟩
        exact ⟨(a1, g1), (a2, g2), (a3, g3), by simp [allCoordValid4, hva, hvg],
          by simp [vecIntToZMod, ha1, hg1], by simp [vecIntToZMod, ha2, hg2],
          by simp [vecIntToZMod, ha3, hg3]⟩
    rcases hex v1 v2 v3 hc with ⟨g1, g2, g3, hvg, hg1, hg2, hg3⟩
    exact ⟨(g1, g2, g3), (allLifts4_mem g1 g2 g3).mpr hvg, by simp [hg1, hg2, hg3]⟩
  · intro ⟨g1, g2, g3⟩ hg
    have ⟨h01, h02, h03, h12, h13, h23⟩ := strongClose_vecIntToZMod_of_valid4 n hn g1 g2 g3
      ((allLifts4_mem g1 g2 g3).mp hg)
    simp [f4, h01, h02, h03, h12, h13, h23]

/-- **Main Theorem 2 (Wrapping-Girth Independence of `c_1..c_4`):**
    For ALL `d : Nat` and ALL `n, m ≥ 5`, the exact normalized Mayer/cluster coefficients
    `c_1^{(d)}, c_2^{(d)}, c_3^{(d)}, c_4^{(d)}` of `|V|^{-1} ln Z(C_n^{⊠d}, λ)` are
    identically equal across `C_n^{⊠d}` and `C_m^{⊠d}` (expressed without denominators). -/
theorem c1_to_c4_indep_of_girth (n m : Nat) (hn : 5 ≤ n) (hm : 5 ≤ m) (d : Nat) :
    ((allVec n d).length : Int) = (n ^ d : Int) ∧
    ((allVec m d).length : Int) = (m ^ d : Int) ∧
    rootedUrsell2 n (by omega) d = rootedUrsell2 m (by omega) d ∧
    rootedUrsell3 n (by omega) d = rootedUrsell3 m (by omega) d ∧
    rootedUrsell4 n (by omega) d = rootedUrsell4 m (by omega) d ∧
    (m ^ d : Int) * (factIndep2 (allVec n d) (strongClose n) - ((allVec n d).length : Int) ^ 2) =
      (n ^ d : Int) * (factIndep2 (allVec m d) (strongClose m) - ((allVec m d).length : Int) ^ 2) ∧
    (m ^ d : Int) * totalUrsell3 (allVec n d) (strongClose n) =
      (n ^ d : Int) * totalUrsell3 (allVec m d) (strongClose m) ∧
    (m ^ d : Int) * totalUrsell4 (allVec n d) (strongClose n) =
      (n ^ d : Int) * totalUrsell4 (allVec m d) (strongClose m) := by
  have hr2 : rootedUrsell2 n (by omega) d = rootedUrsell2 m (by omega) d := by
    rw [rootedUrsell2_eq_neg_three_pow n hn d, rootedUrsell2_eq_neg_three_pow m hm d]
  have hr3 : rootedUrsell3 n (by omega) d = rootedUrsell3 m (by omega) d := by
    rw [rootedUrsell3_eq_universal n hn d, rootedUrsell3_eq_universal m hm d]
  have hr4 : rootedUrsell4 n (by omega) d = rootedUrsell4 m (by omega) d := by
    rw [rootedUrsell4_eq_universal n hn d, rootedUrsell4_eq_universal m hm d]
  refine ⟨by simp [allVec_length], by simp [allVec_length], hr2, hr3, hr4, ?_, ?_, ?_⟩
  · have hn2 := mayer_eq_ursell2 (allVec n d) (strongClose n)
    have hm2 := mayer_eq_ursell2 (allVec m d) (strongClose m)
    rw [show ((allVec n d).length : Int) ^ 2 = ((allVec n d).length : Int) * ((allVec n d).length : Int) by
      simp [Int.pow_succ, Int.pow_zero]]
    rw [show ((allVec m d).length : Int) ^ 2 = ((allVec m d).length : Int) * ((allVec m d).length : Int) by
      simp [Int.pow_succ, Int.pow_zero]]
    rw [hn2, hm2, totalUrsell2_eq_rooted n (by omega) d, totalUrsell2_eq_rooted m (by omega) d, hr2]
    exact Int.mul_left_comm ..
  · rw [totalUrsell3_eq_rooted n (by omega) d, totalUrsell3_eq_rooted m (by omega) d, hr3]
    exact Int.mul_left_comm ..
  · rw [totalUrsell4_eq_rooted n (by omega) d, totalUrsell4_eq_rooted m (by omega) d, hr4]
    exact Int.mul_left_comm ..

theorem c1_to_c4_C5_eq_C7_eq_C9 (d : Nat) :
    rootedUrsell2 5 (by omega) d = rootedUrsell2 7 (by omega) d ∧
    rootedUrsell2 7 (by omega) d = rootedUrsell2 9 (by omega) d ∧
    rootedUrsell3 5 (by omega) d = rootedUrsell3 7 (by omega) d ∧
    rootedUrsell3 7 (by omega) d = rootedUrsell3 9 (by omega) d ∧
    rootedUrsell4 5 (by omega) d = rootedUrsell4 7 (by omega) d ∧
    rootedUrsell4 7 (by omega) d = rootedUrsell4 9 (by omega) d := by
  have h57 := c1_to_c4_indep_of_girth 5 7 (by omega) (by omega) d
  have h79 := c1_to_c4_indep_of_girth 7 9 (by omega) (by omega) d
  exact ⟨h57.2.2.1, h79.2.2.1, h57.2.2.2.1, h79.2.2.2.1, h57.2.2.2.2.1, h79.2.2.2.2.1⟩

/-- Exact `d = 1` values of `k! * c_k` for ALL `n ≥ 5`: `(1, -3, 20, -210)`,
    i.e. `c_1 = 1, c_2 = -3/2, c_3 = 10/3, c_4 = -35/4`. -/
theorem universal_d1_values :
    (rootedUrsell2 5 (by omega) 1, universalUrsell3 1, universalUrsell4 1) = (-3, 20, -210) := by
  let g4 (p : Int × Int × Int) : Int :=
    ursell4 (intClose 0 p.1) (intClose 0 p.2.1) (intClose 0 p.2.2)
            (intClose p.1 p.2.1) (intClose p.1 p.2.2) (intClose p.2.1 p.2.2)
  let sl (a1 : Int) : Int :=
    sumMapInt (intBox 3) fun a2 => sumMapInt (intBox 3) fun a3 =>
      if validLift4 a1 a2 a3 then g4 (a1, a2, a3) else 0
  have hsm3 : sl (-3) = -2 := by decide
  have hsm2 : sl (-2) = -16 := by decide
  have hsm1 : sl (-1) = -58 := by decide
  have hs0  : sl 0    = -58 := by decide
  have hs1  : sl 1    = -58 := by decide
  have hs2  : sl 2    = -16 := by decide
  have hs3  : sl 3    = -2  := by decide
  have hsum_box : sumMapInt (intBox 3) sl = -210 := by
    have hb : intBox 3 = [-3, -2, -1, 0, 1, 2, 3] := rfl
    rw [hb]
    change sl (-3) + (sl (-2) + (sl (-1) + (sl 0 + (sl 1 + (sl 2 + (sl 3 + 0)))))) = -210
    rw [hsm3, hsm2, hsm1, hs0, hs1, hs2, hs3]
    rfl
  have hfilt_sum : ∀ (l : List (Int × Int × Int)),
      sumMapInt (l.filter fun p => validLift4 p.1 p.2.1 p.2.2) g4 =
      sumMapInt l (fun p => if validLift4 p.1 p.2.1 p.2.2 then g4 p else 0) := by
    intro l; induction l with
    | nil => rfl
    | cons p _ ih => cases hp : validLift4 p.1 p.2.1 p.2.2 <;> simp [sumMapInt, hp, ih]
  have hvalid_eq : sumMapInt validLifts4List g4 = sumMapInt (intBox 3) sl := by
    unfold validLifts4List
    rw [hfilt_sum, sumMapInt_flatMap]
    refine sumMapInt_congr fun a1 _ => ?_
    rw [sumMapInt_flatMap]
    refine sumMapInt_congr fun a2 _ => ?_
    rw [sumMapInt_map]
  have hr2 : rootedUrsell2 5 (by omega) 1 = -3 := by
    rw [rootedUrsell2_eq_neg_three_pow 5 (by omega) 1]; decide
  have hr3 : universalUrsell3 1 = 20 := rfl
  have hr4 : universalUrsell4 1 = -210 := by
    unfold universalUrsell4 allLifts4
    have h1 : sumMapInt (validLifts4List.flatMap fun (a1, a2, a3) =>
        [(PUnit.unit, PUnit.unit, PUnit.unit)].map fun (r1, r2, r3) => ((a1, r1), (a2, r2), (a3, r3)))
        (fun (g1, g2, g3) =>
          ursell4 (strongCloseInt (vecIntZero 1) g1) (strongCloseInt (vecIntZero 1) g2)
                  (strongCloseInt (vecIntZero 1) g3) (strongCloseInt g1 g2)
                  (strongCloseInt g1 g3) (strongCloseInt g2 g3)) =
      sumMapInt validLifts4List g4 := by
      rw [sumMapInt_flatMap]
      refine sumMapInt_congr fun ⟨a1, a2, a3⟩ _ => ?_
      simp [sumMapInt, strongCloseInt, vecIntZero, g4]
    exact h1.trans (hvalid_eq.trans hsum_box)
  rw [hr2, hr3, hr4]

/-! ## Section 6: Part C — Sharpness at `k = 5`: Wrapping 5-Walk Count `53^d - 51^d` -/

def vecIntBox (B : Nat) : (d : Nat) → List (Vec Int d)
  | 0 => [PUnit.unit]
  | d + 1 => (intBox B).flatMap fun x => (vecIntBox B d).map fun xs => (x, xs)

def stepSum : {k : Nat} → Vec Int k → Int
  | 0, _ => 0
  | _ + 1, (x, xs) => x + stepSum xs

/-- Fast recursive count of `k`-step walks in `{-1, 0, 1}^k` with exact sum `t`. -/
def countWalkSum : (k : Nat) → (t : Int) → Nat
  | 0, t => if t = 0 then 1 else 0
  | k + 1, t => countWalkSum k (t - (-1)) + countWalkSum k (t - 0) + countWalkSum k (t - 1)

theorem countFilter_vecIntBox_stepSum (k : Nat) (t : Int) :
    countFilter (vecIntBox 1 k) (fun s => decide (stepSum s = t)) = countWalkSum k t := by
  induction k generalizing t with
  | zero =>
    unfold vecIntBox countFilter stepSum countWalkSum
    by_cases h : t = 0
    · subst h; simp
    · simp [h, Ne.symm h]
  | succ k ih =>
    unfold vecIntBox
    rw [countFilter_flatMap]
    have hinner : ∀ x : Int,
        countFilter ((vecIntBox 1 k).map fun xs => (x, xs)) (fun s : Vec Int (k + 1) => decide (stepSum s = t)) =
          countWalkSum k (t - x) := by
      intro x; rw [countFilter_map]
      rw [countFilter_congr fun xs _ => show decide (stepSum (k := k + 1) (x, xs) = t) = decide (stepSum xs = t - x) by
        apply Bool.eq_iff_iff.mpr
        simp only [decide_eq_true_eq]
        change x + stepSum xs = t ↔ stepSum xs = t - x
        omega]
      exact ih (t - x)
    simp only [hinner]
    change countWalkSum k (t - (-1)) + (countWalkSum k (t - 0) + (countWalkSum k (t - 1) + 0)) =
      countWalkSum k (t - (-1)) + countWalkSum k (t - 0) + countWalkSum k (t - 1)
    omega

def steps5 : List (Vec Int 5) := vecIntBox 1 5
def closed5Walk_nonwrap (s : Vec Int 5) : Bool := decide (stepSum s = 0)
def closed5Walk_mod5 (s : Vec Int 5) : Bool := decide (stepSum s % 5 = 0)
def closed5Walk_mod7 (s : Vec Int 5) : Bool := decide (stepSum s % 7 = 0)

theorem stepSum_mem_range {k : Nat} (s : Vec Int k) (hs : s ∈ vecIntBox 1 k) :
    -(k : Int) ≤ stepSum s ∧ stepSum s ≤ (k : Int) := by
  induction k with
  | zero => rcases s with ⟨⟩; simp [stepSum]
  | succ k ih =>
    rcases s with ⟨x, xs⟩
    rcases List.mem_flatMap.mp hs with ⟨a, ha, hm⟩
    rcases List.mem_map.mp hm with ⟨bs, hbs, heq⟩
    have hae : a = x := congrArg Prod.fst heq
    have hbe : bs = xs := congrArg Prod.snd heq
    subst hae; subst hbe
    have ⟨hx1, hx2⟩ := (intBox_mem 1 a).mp ha
    have ⟨hs1, hs2⟩ := ih bs hbs
    simp only [stepSum]; omega

private theorem countFilter_eq_sum_targets (l : List (Vec Int 5)) (ts : List Int) (p : Vec Int 5 → Bool)
    (hnd : ts.Nodup) (hiff : ∀ s ∈ l, p s = true ↔ stepSum s ∈ ts) :
    countFilter l p = sumMap ts (fun t => countFilter l (fun s => decide (stepSum s = t))) := by
  induction ts generalizing p with
  | nil =>
    have h0 : ∀ s ∈ l, p s = false := fun s hs => by
      cases hp : p s
      · rfl
      · exact absurd ((hiff s hs).mp hp) List.not_mem_nil
    simp [sumMap]; rw [countFilter_congr h0]
    clear h0 hiff
    induction l with | nil => rfl | cons _ _ ih => simp [countFilter_cons, ih]
  | cons t rest ih =>
    have ⟨htn, hrnd⟩ := List.nodup_cons.mp hnd
    have hsp := countFilter_split l p (fun s => decide (stepSum s = t))
    have h1 : countFilter l (fun s => p s && decide (stepSum s = t)) =
        countFilter l (fun s => decide (stepSum s = t)) :=
      countFilter_congr fun s hs => by
        by_cases heq : stepSum s = t
        · simp [heq, (hiff s hs).mpr (heq ▸ List.mem_cons_self ..)]
        · simp [heq]
    have h2 : countFilter l (fun s => p s && !decide (stepSum s = t)) =
        sumMap rest (fun u => countFilter l (fun s => decide (stepSum s = u))) :=
      ih (fun s => p s && !decide (stepSum s = t)) hrnd (fun s hs => by
        simp only [Bool.and_eq_true, Bool.not_eq_true', decide_eq_false_iff_not]
        constructor
        · rintro ⟨hp, hne⟩
          cases (hiff s hs).mp hp with
          | head => exact absurd rfl hne
          | tail _ hm => exact hm
        · intro hm
          exact ⟨(hiff s hs).mpr (List.mem_cons_of_mem _ hm), fun heq => htn (heq ▸ hm)⟩)
    rw [hsp, h1, h2]; rfl

theorem count_closed5Walk_nonwrap : countFilter steps5 closed5Walk_nonwrap = 51 := by
  unfold steps5 closed5Walk_nonwrap
  rw [countFilter_vecIntBox_stepSum]
  rfl

theorem count_closed5Walk_mod5 : countFilter steps5 closed5Walk_mod5 = 53 := by
  rw [countFilter_eq_sum_targets steps5 [-5, 0, 5] closed5Walk_mod5 (by decide) ?_]
  · simp only [sumMap, steps5]; rfl
  · intro s hs
    have ⟨hlo, hhi⟩ := stepSum_mem_range s hs
    simp only [closed5Walk_mod5, decide_eq_true_eq, List.mem_cons, List.not_mem_nil, or_false]
    omega

theorem count_closed5Walk_mod7 : countFilter steps5 closed5Walk_mod7 = 51 := by
  rw [countFilter_eq_sum_targets steps5 [0] closed5Walk_mod7 (by decide) ?_]
  · simp only [sumMap, steps5]; rfl
  · intro s hs
    have ⟨hlo, hhi⟩ := stepSum_mem_range s hs
    simp only [closed5Walk_mod7, decide_eq_true_eq, List.mem_cons, List.not_mem_nil, or_false]
    omega

theorem count_wrapping5Walk_mod5 :
    countFilter steps5 (fun s => closed5Walk_mod5 s && !closed5Walk_nonwrap s) = 2 := by
  rw [countFilter_and_eq_sub steps5 closed5Walk_mod5 closed5Walk_nonwrap]
  · rw [count_closed5Walk_mod5, count_closed5Walk_nonwrap]
  · intro s _ hs
    simp only [closed5Walk_nonwrap, closed5Walk_mod5, decide_eq_true_eq] at hs ⊢
    omega

theorem count_wrapping5Walk_mod7 :
    countFilter steps5 (fun s => closed5Walk_mod7 s && !closed5Walk_nonwrap s) = 0 := by
  rw [countFilter_and_eq_sub steps5 closed5Walk_mod7 closed5Walk_nonwrap]
  · rw [count_closed5Walk_mod7, count_closed5Walk_nonwrap]
  · intro s _ hs
    simp only [closed5Walk_nonwrap, closed5Walk_mod7, decide_eq_true_eq] at hs ⊢
    omega

def allClosed5Walks (pred : Vec Int 5 → Bool) : (d : Nat) → List (Vec (Vec Int 5) d)
  | 0 => [PUnit.unit]
  | d + 1 => (steps5.filter pred).flatMap fun s => (allClosed5Walks pred d).map fun ss => (s, ss)

theorem length_allClosed5Walks (pred : Vec Int 5 → Bool) (d : Nat) :
    (allClosed5Walks pred d).length = (countFilter steps5 pred) ^ d := by
  induction d with
  | zero => rfl
  | succ d ih =>
    unfold allClosed5Walks
    rw [flatMap_map_length, ih, Nat.pow_succ, Nat.mul_comm]
    rfl

theorem closed5Walks_5_eq (d : Nat) : (allClosed5Walks closed5Walk_mod5 d).length = 53 ^ d := by
  rw [length_allClosed5Walks, count_closed5Walk_mod5]

theorem closed5Walks_7_eq (d : Nat) : (allClosed5Walks closed5Walk_mod7 d).length = 51 ^ d := by
  rw [length_allClosed5Walks, count_closed5Walk_mod7]

/-- Wrapping 5-walk excess on `C_5^{⊠d}` vs `C_7^{⊠d}` for ALL `d : Nat`: `53^d - 51^d`. -/
theorem wrapping5Walks_diff_eq (d : Nat) :
    (allClosed5Walks closed5Walk_mod5 d).length - (allClosed5Walks closed5Walk_mod7 d).length =
      53 ^ d - 51 ^ d := by
  rw [closed5Walks_5_eq, closed5Walks_7_eq]

def logSeriesScaled5 (i1 i2 i3 i4 i5 : Int) : Int × Int × Int × Int × Int :=
  let c1 := i1
  let s2 := 2 * i2 - i1 ^ 2
  let s3 := 6 * i3 - 6 * i1 * i2 + 2 * i1 ^ 3
  let s4 := 24 * i4 - 24 * i1 * i3 - 12 * i2 ^ 2 + 24 * i1 ^ 2 * i2 - 6 * i1 ^ 4
  let s5 := 120 * i5 - 120 * i1 * i4 - 120 * i2 * i3 + 120 * i1 ^ 2 * i3 +
            120 * i1 * i2 ^ 2 - 120 * i1 ^ 3 * i2 + 24 * i1 ^ 5
  (c1, s2, s3, s4, s5)

/-- Exact verification of `c_1..c_4` equality and `10 * (c_5(C_5^d) - c_5(C_7^d)) = -(53^d - 51^d)`
    at `d = 1` (`-1/5`) and `d = 2` (`-104/5`), plus `C_9` at `d = 1`. -/
theorem exact_mayer_values_C5_C7_C9 :
    let (_, c2_5, c3_5, c4_5, c5_5) := logSeriesScaled5 5 5 0 0 0
    let (_, c2_7, c3_7, c4_7, c5_7) := logSeriesScaled5 7 14 7 0 0
    let (_, c2_9, c3_9, c4_9, c5_9) := logSeriesScaled5 9 27 30 9 0
    let (_, c2_5sq, c3_5sq, c4_5sq, c5_5sq) := logSeriesScaled5 25 200 600 575 10
    let (_, c2_7sq, c3_7sq, c4_7sq, c5_7sq) := logSeriesScaled5 49 980 10388 63553 229908
    c2_5 * 7 = c2_7 * 5 ∧ c2_7 * 9 = c2_9 * 7 ∧
    c3_5 * 7 = c3_7 * 5 ∧ c3_7 * 9 = c3_9 * 7 ∧
    c4_5 * 7 = c4_7 * 5 ∧ c4_7 * 9 = c4_9 * 7 ∧
    c5_5 = 120 * 5 * 25 ∧ c5_7 * 5 = 120 * 7 * 126 ∧ c5_9 * 5 = 120 * 9 * 126 ∧
    (c5_5 * 7 - c5_7 * 5) = -(12 * 35 * (53 - 51)) ∧
    c2_5sq * 49 = c2_7sq * 25 ∧
    c3_5sq * 49 = c3_7sq * 25 ∧
    c4_5sq * 49 = c4_7sq * 25 ∧
    c5_5sq * 5 = 120 * 25 * 13752 ∧ c5_7sq * 5 = 120 * 49 * 13856 ∧
    (c5_5sq * 49 - c5_7sq * 25) = -(12 * 1225 * (53 ^ 2 - 51 ^ 2)) := by
  decide

end Bucket34NeutralFlips

#print axioms Bucket34NeutralFlips.N0_7_eq
#print axioms Bucket34NeutralFlips.closedNbrInterCard_I0_7
#print axioms Bucket34NeutralFlips.neutralFlip_7_swap
#print axioms Bucket34NeutralFlips.N0_7_table
#print axioms Bucket34NeutralFlips.N0_7_gt_ground_of_ge2
#print axioms Bucket34NeutralFlips.N0_7_d7_ratio_gt_34
#print axioms Bucket34NeutralFlips.sum_closedNbrInterCard_I0_7
#print axioms Bucket34NeutralFlips.countM2Stratum_7_eq
#print axioms Bucket34NeutralFlips.N0_5_eq
#print axioms Bucket34NeutralFlips.N0_5_table
#print axioms Bucket34NeutralFlips.mayer_eq_ursell2
#print axioms Bucket34NeutralFlips.mayer_eq_ursell3
#print axioms Bucket34NeutralFlips.mayer_eq_ursell4
#print axioms Bucket34NeutralFlips.rootedUrsell2_eq_neg_three_pow
#print axioms Bucket34NeutralFlips.rootedUrsell3_eq_universal
#print axioms Bucket34NeutralFlips.rootedUrsell4_eq_universal
#print axioms Bucket34NeutralFlips.c1_to_c4_indep_of_girth
#print axioms Bucket34NeutralFlips.c1_to_c4_C5_eq_C7_eq_C9
#print axioms Bucket34NeutralFlips.universal_d1_values
#print axioms Bucket34NeutralFlips.closed5Walks_5_eq
#print axioms Bucket34NeutralFlips.closed5Walks_7_eq
#print axioms Bucket34NeutralFlips.wrapping5Walks_diff_eq
#print axioms Bucket34NeutralFlips.exact_mayer_values_C5_C7_C9
